#ifndef G2_STEP10_KAPF_MPFR_H
#define G2_STEP10_KAPF_MPFR_H

/*
 * Step 10 Outward-Rounded MPFR-192 Mean-Value Factor kappa (kapf_repaired.py)
 * at a = 1/300.
 *
 * Uses pure outward-rounded interval bounds over radial/angular cells (nr, nt, nc)
 * and enforces R^2 > 1.0001 * a^2 on every cell.
 * NEVER compile with -ffast-math.
 */

#include "step10_kern_mpfr.h"

static inline void s10_kap1(
    iv_t *out, const s11_ctx_t *ctx, const iv_t *Rm,
    const iv_t *r0, const iv_t *r1, long C_si
) {
    iv_t x1, F1, C_iv, one, two, eight, c10, c12, t1, t2, term1, term2, term3;
    iv_init(&x1); iv_init(&F1); iv_init(&C_iv); iv_init(&one); iv_init(&two);
    iv_init(&eight); iv_init(&c10); iv_init(&c12); iv_init(&t1); iv_init(&t2);
    iv_init(&term1); iv_init(&term2); iv_init(&term3);

    iv_set_si(&C_iv, C_si); iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_set_si(&eight, 8); iv_set_si(&c10, 10); iv_set_si(&c12, 12);

    s11_eh_x(&x1, ctx, Rm);
    iv_sub(&F1, &one, &x1);

    /* term1 = 12 * x1 / (Rm * F1) * (s42 * r1 + sqrt(7) * r1^8 / (8 * r0^7)) */
    iv_mul(&t1, &ctx->sq42, r1);
    iv_pow_ui(&t2, r1, 8); iv_mul(&t2, &ctx->sq7, &t2);
    iv_pow_ui(&term1, r0, 7); iv_mul(&term1, &eight, &term1);
    iv_div(&t2, &t2, &term1); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &c12, &x1); iv_mul(&term1, Rm, &F1); iv_div(&t2, &t2, &term1);
    iv_mul(&term1, &t2, &t1);

    /* term2 = 2 * x1^2 / (F1 * Rm) * r1 */
    iv_sqr(&t1, &x1); iv_mul(&t1, &two, &t1); iv_mul(&t1, &t1, r1);
    iv_mul(&t2, &F1, Rm); iv_div(&term2, &t1, &t2);

    /* term3 = C * x1 / Rm^2 * r1^2 / 10 */
    iv_sqr(&t1, r1); iv_mul(&t1, &x1, &t1); iv_mul(&t1, &C_iv, &t1);
    iv_sqr(&t2, Rm); iv_mul(&t2, &c10, &t2); iv_div(&term3, &t1, &t2);

    iv_add(out, &term1, &term2);
    iv_add(out, out, &term3);

    iv_clear(&x1); iv_clear(&F1); iv_clear(&C_iv); iv_clear(&one); iv_clear(&two);
    iv_clear(&eight); iv_clear(&c10); iv_clear(&c12); iv_clear(&t1); iv_clear(&t2);
    iv_clear(&term1); iv_clear(&term2); iv_clear(&term3);
}

static inline void s10_kap2(
    iv_t *out, const s11_ctx_t *ctx, const iv_t *P, const iv_t *r0,
    const iv_t *r1, int nr, int nt, int nc, long C_si
) {
    iv_require(nr >= 2 && nr <= 60 && nt >= 2 && nt <= 60 && nc >= 2 && nc <= 60, "s10_kap2 sizes");
    iv_t e[61], ps[61], cs[61], B, d2, xp, P2, a2_lim, C_iv, eight_pi3, two_pi;
    iv_t one, two, five, seven, c10, c42, r0_5, r0_7, r0_14, t1, t2, t3;
    for (int i = 0; i <= nr; i++) iv_init(&e[i]);
    for (int i = 0; i <= nt; i++) iv_init(&ps[i]);
    for (int i = 0; i <= nc; i++) iv_init(&cs[i]);
    iv_init(&B); iv_init(&d2); iv_init(&xp); iv_init(&P2); iv_init(&a2_lim); iv_init(&C_iv);
    iv_init(&eight_pi3); iv_init(&two_pi);
    iv_init(&one); iv_init(&two); iv_init(&five); iv_init(&seven); iv_init(&c10); iv_init(&c42);
    iv_init(&r0_5); iv_init(&r0_7); iv_init(&r0_14);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&C_iv, C_si);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&five, 5); iv_set_si(&seven, 7);
    iv_set_si(&c10, 10); iv_set_si(&c42, 42);

    iv_pow_ui(&r0_5, r0, 5);
    iv_pow_ui(&r0_7, r0, 7);
    iv_sqr(&r0_14, &r0_7);
    iv_mul(&B, &ctx->S6, &r0_7); iv_div(&B, &B, &seven);
    iv_sqr(&P2, P);
    iv_sqr(&t1, &ctx->a); iv_set_str(&t2, "1.0001"); iv_mul(&a2_lim, &t2, &t1);

    iv_pow_ui(&t1, &ctx->pi_iv, 3); iv_set_si(&t2, 8); iv_mul(&eight_pi3, &t2, &t1);
    iv_div(&two_pi, &two, &ctx->pi_iv);

    s11_eh_x(&t1, ctx, P);
    iv_sub(&t2, &one, &t1);
    iv_mul(&xp, &ctx->sq2, &t1); iv_div(&xp, &xp, &t2);

    /* Build radial geometric grid e[0..nr] from r1 to r0 (exact point intervals) */
    iv_div(&t1, r0, r1);
    iv_set(&e[0], r1); iv_lo_point(&e[0], &e[0]);
    for (int i = 1; i < nr; i++) {
        iv_pow_frac_si(&t2, &t1, i, nr);
        iv_mul(&e[i], r1, &t2);
        iv_up_point(&e[i], &e[i]);
    }
    iv_set(&e[nr], r0); iv_up_point(&e[nr], &e[nr]);
    for (int i = 0; i <= nt; i++) iv_set_frac_si(&ps[i], i, nt);
    for (int i = 0; i <= nc; i++) iv_set_frac_si(&cs[i], -nc + 2 * i, nc);

    /* Precompute angular factors ang[k] for k = 0..nc-1 */
    iv_t ang_tab[60];
    for (int k = 0; k < nc; k++) {
        iv_init(&ang_tab[k]);
        if (2 * k <= nc && nc <= 2 * (k + 1)) {
            iv_set_si(&t1, 1);
        } else {
            iv_sqr(&t1, &cs[k]); iv_sub(&t1, &one, &t1);
            iv_sqr(&t2, &cs[k + 1]); iv_sub(&t2, &one, &t2);
            iv_max(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
        }
        iv_sub(&t2, &cs[k + 1], &cs[k]);
        iv_mul(&t1, &two_pi, &t1); iv_mul(&ang_tab[k], &t1, &t2);
    }

    iv_set_si(&d2, 0);
    iv_t H, G, w, vol7, n0, n1, dens, cand0, cand1, cand2, n_star, R2_lo, R, x_, F, er;
    iv_init(&H); iv_init(&G); iv_init(&w); iv_init(&vol7);
    iv_init(&n0); iv_init(&n1); iv_init(&dens);
    iv_init(&cand0); iv_init(&cand1); iv_init(&cand2); iv_init(&n_star);
    iv_init(&R2_lo); iv_init(&R); iv_init(&x_); iv_init(&F); iv_init(&er);

    for (int i = 0; i < nr; i++) {
        const iv_t *q0 = &e[i], *q1 = &e[i + 1];
        /* H = sqrt(42 * q0^-14 + 7 / r0^14) / S6 */
        iv_pow_ui(&t1, q0, 14); iv_div(&t1, &c42, &t1);
        iv_div(&t2, &seven, &r0_14); iv_add(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
        iv_div(&H, &t1, &ctx->S6);

        /* G = q0^-6 / S6 */
        iv_pow_ui(&t1, q0, 6); iv_mul(&t1, &t1, &ctx->S6); iv_div(&G, &one, &t1);

        /* w = max(0, (q0^-5 / 5 + q1^2 / (2 * r0^7) - 7 / (10 * r0^5)) / S6) */
        iv_pow_ui(&t1, q0, 5); iv_mul(&t1, &five, &t1); iv_div(&t1, &one, &t1);
        iv_sqr(&t2, q1); iv_mul(&t3, &two, &r0_7); iv_div(&t2, &t2, &t3); iv_add(&t1, &t1, &t2);
        iv_mul(&t3, &c10, &r0_5); iv_div(&t2, &seven, &t3); iv_sub(&t1, &t1, &t2);
        iv_div(&w, &t1, &ctx->S6);
        if (mpfr_sgn(w.hi) > 0) iv_up_point(&w, &w);
        else iv_set_si(&w, 0);

        iv_pow_ui(&t1, q1, 7); iv_pow_ui(&t2, q0, 7); iv_sub(&t1, &t1, &t2); iv_div(&vol7, &t1, &seven);

        for (int j = 0; j < nt; j++) {
            const iv_t *s0 = &ps[j], *s1 = &ps[j + 1];
            iv_sqrt(&t1, s0); iv_mul(&n0, q0, &t1);
            iv_sqrt(&t1, s1); iv_mul(&n1, q1, &t1);

            /* dens = (1/2) * s1 * sqrt(1 - s0) * (s1 - s0) * 8 * pi^3 */
            iv_sub(&t1, &one, s0); iv_sqrt(&t1, &t1);
            iv_sub(&t2, s1, s0);
            iv_mul(&dens, s1, &t1); iv_mul(&dens, &dens, &t2);
            iv_mul(&dens, &dens, &eight_pi3); iv_div(&dens, &dens, &two);

            for (int k = 0; k < nc; k++) {
                const iv_t *fc0 = &cs[k];
                /* cand0 = P^2 + n0^2 + 2*P*n0*fc0, cand1 = P^2 + n1^2 + 2*P*n1*fc0 */
                iv_sqr(&t1, &n0); iv_add(&cand0, &P2, &t1);
                iv_mul(&t2, &two, P); iv_mul(&t2, &t2, &n0); iv_mul(&t2, &t2, fc0);
                iv_add(&cand0, &cand0, &t2);

                iv_sqr(&t1, &n1); iv_add(&cand1, &P2, &t1);
                iv_mul(&t2, &two, P); iv_mul(&t2, &t2, &n1); iv_mul(&t2, &t2, fc0);
                iv_add(&cand1, &cand1, &t2);

                mpfr_min(R2_lo.lo, cand0.lo, cand1.lo, MPFR_RNDD);
                iv_mul(&n_star, P, fc0); iv_neg(&n_star, &n_star);
                if (mpfr_greaterequal_p(n_star.hi, n0.lo) && mpfr_lessequal_p(n_star.lo, n1.hi)) {
                    iv_sqr(&t1, fc0); iv_sub(&t1, &one, &t1); iv_mul(&cand2, &P2, &t1);
                    mpfr_min(R2_lo.lo, R2_lo.lo, cand2.lo, MPFR_RNDD);
                }
                mpfr_set(R2_lo.hi, R2_lo.lo, MPFR_RNDU);
                iv_require(mpfr_greater_p(R2_lo.lo, a2_lim.hi), "s10_kap2: R^2 > 1.0001 * a^2");

                iv_sqrt(&R, &R2_lo);
                s11_eh_x(&x_, ctx, &R);
                iv_sub(&F, &one, &x_);

                /* er = (x_/F)*(sqrt(2)*H + x_*G/R) + xp*H + C*x_/R^2*w */
                iv_mul(&t1, &ctx->sq2, &H);
                iv_mul(&t2, &x_, &G); iv_div(&t2, &t2, &R); iv_add(&t1, &t1, &t2);
                iv_div(&t2, &x_, &F); iv_mul(&er, &t2, &t1);
                iv_mul(&t1, &xp, &H); iv_add(&er, &er, &t1);
                iv_mul(&t1, &C_iv, &x_); iv_div(&t1, &t1, &R2_lo); iv_mul(&t1, &t1, &w);
                iv_add(&er, &er, &t1);

                iv_sqr(&t1, &er);
                iv_mul(&t2, &vol7, &dens); iv_mul(&t2, &t2, &ang_tab[k]); iv_mul(&t2, &t2, &t1);
                iv_add(&d2, &d2, &t2);
            }
        }
        iv_up_point(&d2, &d2);
    }

    iv_mul(&t1, &d2, &B); iv_sqrt(out, &t1); iv_up_point(out, out);

    iv_clear(&H); iv_clear(&G); iv_clear(&w); iv_clear(&vol7);
    iv_clear(&n0); iv_clear(&n1); iv_clear(&dens);
    iv_clear(&cand0); iv_clear(&cand1); iv_clear(&cand2); iv_clear(&n_star);
    iv_clear(&R2_lo); iv_clear(&R); iv_clear(&x_); iv_clear(&F); iv_clear(&er);
    for (int k = 0; k < nc; k++) iv_clear(&ang_tab[k]);
    for (int i = 0; i <= nr; i++) iv_clear(&e[i]);
    for (int i = 0; i <= nt; i++) iv_clear(&ps[i]);
    for (int i = 0; i <= nc; i++) iv_clear(&cs[i]);
    iv_clear(&B); iv_clear(&d2); iv_clear(&xp); iv_clear(&P2); iv_clear(&a2_lim); iv_clear(&C_iv);
    iv_clear(&eight_pi3); iv_clear(&two_pi);
    iv_clear(&one); iv_clear(&two); iv_clear(&five); iv_clear(&seven); iv_clear(&c10); iv_clear(&c42);
    iv_clear(&r0_5); iv_clear(&r0_7); iv_clear(&r0_14);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s10_kappa(
    iv_t *out, const s11_ctx_t *ctx, const iv_t *p, const iv_t *r0,
    const iv_t *r1, const iv_t *s, long C_si, int n
) {
    int nt = (n * 3) / 4;
    iv_t acc, pr, e2, rho, q, rr, c, D1, h2, X, sh, q_sh, one, two, four, six, c10, C_iv, t1, t2, t3;
    iv_init(&acc); iv_init(&pr); iv_init(&e2); iv_init(&rho); iv_init(&q); iv_init(&rr);
    iv_init(&c); iv_init(&D1); iv_init(&h2); iv_init(&X); iv_init(&sh); iv_init(&q_sh);
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&six); iv_init(&c10); iv_init(&C_iv);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4); iv_set_si(&six, 6);
    iv_set_si(&c10, 10); iv_set_si(&C_iv, C_si);

    s10_kap2(&t1, ctx, p, r0, r1, n, nt, n, C_si);
    iv_add(&acc, &one, &t1);

    iv_sub(&t1, p, r1);
    s10_kap1(&pr, ctx, &t1, r0, r1, C_si);
    iv_sub(&t2, r0, r1);
    s10_kap2(&e2, ctx, &t1, &t2, s, n, nt, n, C_si);

    /* cc(r1) = (r0 / (r0 - r1))^(7/2) */
    iv_div(&t3, r0, &t2); iv_pow_frac_si(&t3, &t3, 7, 2);
    iv_add(&e2, &one, &e2); iv_mul(&t3, &t3, &e2); iv_mul(&t3, &pr, &t3);
    iv_add(&acc, &acc, &t3);

    iv_sub(&t1, &t1, s);
    s10_kap1(&t3, ctx, &t1, &t2, s, C_si);
    iv_mul(&pr, &pr, &t3);

    iv_mul(&t1, &two, s); iv_add(&rho, r1, &t1);
    iv_sub(&q, p, &rho);
    iv_sub(&rr, r0, &rho);
    iv_div(&t1, r0, &rr); iv_pow_frac_si(&c, &t1, 7, 2);

    s10_kap1(&D1, ctx, &q, &rr, s, C_si);
    iv_div(&sh, s, &two);
    s10_kap2(&h2, ctx, &q, &rr, &sh, n, nt, n, C_si);
    iv_sub(&q_sh, &q, &sh);
    s11_eh_x(&t1, ctx, &q_sh);
    iv_sub(&t2, &one, &t1); iv_div(&X, &t1, &t2);

    iv_add(&t1, &one, &h2); iv_mul(&t1, &c, &t1); iv_mul(&t1, &pr, &t1);
    iv_add(&acc, &acc, &t1);
    iv_mul(&pr, &pr, &D1); iv_div(&pr, &pr, &two);

    for (int j = 3; j < 30; j++) {
        iv_t p2j, tail;
        iv_init(&p2j); iv_init(&tail);
        iv_pow_ui(&p2j, &two, (unsigned long)(j - 1));
        /* tail = (4*sqrt(2)*X)^2 * 6 * (rr / (s / 2^(j-1)))^7 = 192 * X^2 * (rr * 2^(j-1) / s)^7 */
        iv_mul(&t1, &rr, &p2j); iv_div(&t1, &t1, s); iv_pow_ui(&t1, &t1, 7);
        iv_sqr(&t2, &X); iv_set_si(&t3, 192); iv_mul(&t2, &t3, &t2); iv_mul(&tail, &t2, &t1);

        iv_sqr(&t1, &h2); iv_add(&t1, &t1, &tail); iv_sqrt(&t1, &t1); iv_add(&t1, &one, &t1);
        iv_mul(&t1, &c, &t1); iv_mul(&t1, &pr, &t1);
        iv_add(&acc, &acc, &t1);

        iv_mul(&pr, &pr, &D1); iv_div(&pr, &pr, &p2j);
        iv_clear(&p2j); iv_clear(&tail);
    }

    /* D1 / 2^24 < 0.1 and C * X / (q - s/2)^2 * s^2 < 0.1 */
    iv_pow_ui(&t1, &two, 24); iv_div(&t1, &D1, &t1);
    iv_require_lt_exact(&t1, "1/10", "s10_kappa: tail D1/2^24 < 0.1");
    iv_div(&t1, s, &q_sh); iv_sqr(&t1, &t1); iv_mul(&t1, &X, &t1); iv_mul(&t1, &C_iv, &t1);
    iv_require_lt_exact(&t1, "1/10", "s10_kappa: potential in tail < 0.1");

    iv_pow_ui(&t1, &two, 110);
    iv_add(&t2, &one, &h2); iv_mul(&t2, &c, &t2); iv_mul(&t2, &pr, &t2); iv_mul(&t2, &t2, &t1);
    iv_add(&acc, &acc, &t2);

    s11_eh_x(&t1, ctx, &q); iv_mul(&t1, &c10, &t1); iv_add(&t1, &one, &t1);
    iv_mul(out, &acc, &t1);
    iv_up_point(out, out);

    iv_clear(&acc); iv_clear(&pr); iv_clear(&e2); iv_clear(&rho); iv_clear(&q); iv_clear(&rr);
    iv_clear(&c); iv_clear(&D1); iv_clear(&h2); iv_clear(&X); iv_clear(&sh); iv_clear(&q_sh);
    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&six); iv_clear(&c10); iv_clear(&C_iv);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s10_kbest(
    iv_t *out, const s11_ctx_t *ctx, const iv_t *p, const iv_t *r0, long C_si
) {
    static const char *fr_tab[4] = {"0.16", "0.2", "0.24", "0.28"};
    static const char *fs_tab[2] = {"0.12", "0.16"};
    iv_t best, fr, fs_, r1, s, c25, lim, cur, t1;
    iv_init(&best); iv_init(&fr); iv_init(&fs_); iv_init(&r1); iv_init(&s);
    iv_init(&c25); iv_init(&lim); iv_init(&cur); iv_init(&t1);
    iv_set_str(&c25, "2.5"); iv_set_str(&lim, "0.0055");

    int have = 0;
    for (int i = 0; i < 4; i++) {
        iv_set_str(&fr, fr_tab[i]);
        iv_mul(&r1, &fr, r0);
        for (int j = 0; j < 2; j++) {
            iv_set_str(&fs_, fs_tab[j]);
            iv_mul(&s, &fs_, r0);
            iv_mul(&t1, &c25, &fs_); iv_add(&t1, &fr, &t1); iv_mul(&t1, r0, &t1);
            iv_sub(&t1, p, &t1);
            if (mpfr_less_p(t1.lo, lim.hi)) continue;
            s10_kappa(&cur, ctx, p, r0, &r1, &s, C_si, 40);
            if (!have || mpfr_less_p(cur.hi, best.hi)) {
                iv_set(&best, &cur);
                have = 1;
            }
        }
    }
    iv_require(have, "s10_kbest found admissible split");
    iv_set(out, &best);

    iv_clear(&best); iv_clear(&fr); iv_clear(&fs_); iv_clear(&r1); iv_clear(&s);
    iv_clear(&c25); iv_clear(&lim); iv_clear(&cur); iv_clear(&t1);
}

#endif /* G2_STEP10_KAPF_MPFR_H */
