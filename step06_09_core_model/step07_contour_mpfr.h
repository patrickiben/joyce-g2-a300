#ifndef G2_STEP07_CONTOUR_MPFR_H
#define G2_STEP07_CONTOUR_MPFR_H

/*
 * Step 7 Certified Talbot Contour and 8-Point Time-Rule Taylor Bounds on [0, inf)
 * in 192-bit Outward-Rounded MPFR Ball Arithmetic (Zero scalars.json / contour.npz).
 */

#include "../common/mpfr_ball.h"

#define S7_NK 16

static inline void s7_certify_gauss_legendre(int n, mb_t *xs, mb_t *ws);

typedef struct {
    mcb_t Z[S7_NK];
    mcb_t OM[S7_NK];
    double Z_re_d[S7_NK], Z_im_d[S7_NK];
    mb_t tau[9];      /* tau[0..7] on [1, 4], tau[8] = 4/5 */
    mb_t omt[8];      /* weights for int_1^4 dtau */
    mb_t S0[9], S1[9], S2[9], cinf[9];
    mb_t time_err[4]; /* sigma in {0.02, 0.1, 0.3, 0.5} */
} s7_contour_t;

static inline void s7_certify_contour_and_time_scalars(s7_contour_t *ct) {
    mb_t pi_b, al, h, mu, ca, sa, xk, chx, shx, one, two, pre, t1, t2;
    mb_init(&pi_b); mb_init(&al); mb_init(&h); mb_init(&mu);
    mb_init(&ca); mb_init(&sa); mb_init(&xk); mb_init(&chx); mb_init(&shx);
    mb_init(&one); mb_init(&two); mb_init(&pre); mb_init(&t1); mb_init(&t2);

    mb_pi(&pi_b);
    mb_set_frac_si(&al, 6, 5);    /* alpha = 1.2 */
    mb_set_frac_si(&h, 9, 80);    /* h = 1.8 / 16 */
    mb_set_frac_si(&mu, 54, 5);   /* mu = 2.7 * 16 / 4 = 10.8 */
    mb_set_si(&one, 1);
    mb_set_si(&two, 2);
    mb_cos(&ca, &al);
    mb_sin(&sa, &al);

    mb_mul(&t1, &h, &mu);
    mb_mul(&t2, &two, &pi_b);
    mb_div(&pre, &t1, &t2);

    for (int k = 0; k < S7_NK; k++) {
        mcb_init(&ct->Z[k]);
        mcb_init(&ct->OM[k]);
        mb_set_frac_si(&xk, 9L * (2L * k + 1L), 160L);
        mb_cosh(&chx, &xk);
        mb_sinh(&shx, &xk);
        mb_mul(&t1, &sa, &chx);
        mb_sub(&t1, &one, &t1);
        mb_mul(&ct->Z[k].re, &mu, &t1);
        mb_mul(&t2, &ca, &shx);
        mb_mul(&ct->Z[k].im, &mu, &t2);
        ct->Z_re_d[k] = mpfr_get_d(ct->Z[k].re.mid, MPFR_RNDN);
        ct->Z_im_d[k] = mpfr_get_d(ct->Z[k].im.mid, MPFR_RNDN);
        mb_mul(&t1, &ca, &chx);
        mb_mul(&ct->OM[k].re, &pre, &t1);
        mb_mul(&t2, &sa, &shx);
        mb_mul(&ct->OM[k].im, &pre, &t2);
    }

    for (int i = 0; i < 9; i++) {
        mb_init(&ct->tau[i]);
        mb_init(&ct->S0[i]); mb_init(&ct->S1[i]); mb_init(&ct->S2[i]); mb_init(&ct->cinf[i]);
    }
    for (int i = 0; i < 8; i++) mb_init(&ct->omt[i]);
    for (int i = 0; i < 4; i++) mb_init(&ct->time_err[i]);

    mb_t gx8[8], gw8[8], ln4_h, four_b;
    for (int i = 0; i < 8; i++) { mb_init(&gx8[i]); mb_init(&gw8[i]); }
    mb_init(&ln4_h); mb_init(&four_b);
    s7_certify_gauss_legendre(8, gx8, gw8);
    mb_set_si(&four_b, 4);
    mb_log(&ln4_h, &four_b);
    mb_set_frac_si(&t1, 1, 2);
    mb_mul(&ln4_h, &ln4_h, &t1);
    for (int i = 0; i < 8; i++) {
        mb_add(&t1, &gx8[i], &one);
        mb_mul(&t1, &t1, &ln4_h);
        mb_exp(&ct->tau[i], &t1);
        mb_mul(&t2, &ln4_h, &gw8[i]);
        mb_mul(&ct->omt[i], &t2, &ct->tau[i]);
    }
    mb_set_frac_si(&ct->tau[8], 4, 5);

    int cap_ed = 2048, ned = 1;
    double *ed = (double *)malloc((size_t)cap_ed * sizeof(double));
    iv_require(ed != NULL, "malloc ed");
    ed[0] = 0.0;
    while (ed[ned - 1] < 1.0e9) {
        double step = 0.02 * ed[ned - 1];
        if (step < 0.04) step = 0.04;
        if (ned >= cap_ed) {
            cap_ed *= 2;
            ed = (double *)realloc(ed, (size_t)cap_ed * sizeof(double));
            iv_require(ed != NULL, "realloc ed");
        }
        ed[ned] = ed[ned - 1] + step;
        ned++;
    }

    const int ORD = 24;
    mb_t fac24;
    mb_init(&fac24);
    {
        mpz_t fz;
        mpz_init(fz);
        mpz_fac_ui(fz, (unsigned long)ORD);
        iv_t fiv;
        iv_init(&fiv);
        mpfr_set_z(fiv.lo, fz, MPFR_RNDD);
        mpfr_set_z(fiv.hi, fz, MPFR_RNDU);
        mb_from_iv(&fac24, &fiv);
        iv_clear(&fiv);
        mpz_clear(fz);
    }

    mcb_t ck[S7_NK], pw[S7_NK], inv_z[S7_NK], zt, c_tmp;
    for (int k = 0; k < S7_NK; k++) { mcb_init(&ck[k]); mcb_init(&pw[k]); mcb_init(&inv_z[k]); }
    mcb_init(&zt); mcb_init(&c_tmp);

    mb_t ci, ci_abs, m_b, d_b, ex, q_b, dd, hb, hp, r_sum, rem, x1_b, s0, s1, s2;
    mb_t ab_p, ab_v, den_g, term_g, Xb, mom, rest, tail2, tail1, k_div;
    mb_init(&ci); mb_init(&ci_abs); mb_init(&m_b); mb_init(&d_b); mb_init(&ex);
    mb_init(&q_b); mb_init(&dd); mb_init(&hb); mb_init(&hp); mb_init(&r_sum);
    mb_init(&rem); mb_init(&x1_b); mb_init(&s0); mb_init(&s1); mb_init(&s2);
    mb_init(&ab_p); mb_init(&ab_v); mb_init(&den_g); mb_init(&term_g);
    mb_init(&Xb); mb_init(&mom); mb_init(&rest); mb_init(&tail2); mb_init(&tail1);
    mb_init(&k_div);

    for (int i = 0; i < 9; i++) {
        mb_set_si(&ci, 0);
        for (int k = 0; k < S7_NK; k++) {
            mb_mul(&zt.re, &ct->Z[k].re, &ct->tau[i]);
            mb_mul(&zt.im, &ct->Z[k].im, &ct->tau[i]);
            mcb_exp(&c_tmp, &zt);
            mcb_mul(&ck[k], &ct->OM[k], &c_tmp);
            mb_fma(&ci, &two, &ck[k].re);
        }
        mb_abs_up(&ci_abs, &ci);
        mb_set(&ct->cinf[i], &ci_abs);
        mb_set_si(&s0, 0); mb_set_si(&s1, 0); mb_set_si(&s2, 0);

        for (int e = 0; e + 1 < ned; e++) {
            double mid_d = 0.5 * (ed[e] + ed[e + 1]);
            double rad_d = 0.5 * (ed[e + 1] - ed[e]) * (1.0 + 1.0e-13);
            mb_set_d_exact(&m_b, mid_d);
            mb_set_d_exact(&d_b, rad_d);
            mb_sub(&t1, &m_b, &d_b);
            mb_set_d_exact(&t2, ed[e]);
            iv_require(mb_le_cert(&t1, &t2), "contour panel left coverage");
            mb_add(&x1_b, &m_b, &d_b);
            mb_set_d_exact(&t2, ed[e + 1]);
            iv_require(mb_le_cert(&t2, &x1_b), "contour panel right coverage");

            for (int k = 0; k < S7_NK; k++) {
                mb_add(&zt.re, &ct->Z[k].re, &m_b);
                mb_set(&zt.im, &ct->Z[k].im);
                mcb_div(&pw[k], &ck[k], &zt);
                mb_set_si(&c_tmp.re, -1);
                mb_set_si(&c_tmp.im, 0);
                mcb_div(&inv_z[k], &c_tmp, &zt);
            }
            mb_mul(&t1, &ct->tau[i], &m_b);
            mb_neg(&t1, &t1);
            mb_exp(&ex, &t1);
            mb_add(&t2, &one, &m_b);
            mb_div(&q_b, &one, &t2);
            mb_set_si(&dd, 1);
            mb_set_si(&hb, 0);
            mb_set_si(&hp, 0);

            for (int ord = 0; ord < ORD; ord++) {
                mb_set_si(&r_sum, 0);
                for (int k = 0; k < S7_NK; k++) mb_fma(&r_sum, &two, &pw[k].re);
                mb_sub(&t1, &r_sum, &ex);
                mb_abs_up(&t1, &t1);
                mb_fma(&hb, &t1, &dd);

                mb_mul(&t2, &ci, &q_b);
                mb_sub(&t1, &r_sum, &t2);
                mb_sub(&t1, &t1, &ex);
                mb_abs_up(&t1, &t1);
                mb_fma(&hp, &t1, &dd);

                for (int k = 0; k < S7_NK; k++) {
                    mcb_mul(&c_tmp, &pw[k], &inv_z[k]);
                    mcb_set(&pw[k], &c_tmp);
                }
                mb_set_si(&k_div, -(ord + 1));
                mb_div(&t1, &ct->tau[i], &k_div);
                mb_mul(&ex, &ex, &t1);
                mb_add(&t2, &one, &m_b);
                mb_neg(&t2, &t2);
                mb_div(&q_b, &q_b, &t2);
                mb_mul(&dd, &dd, &d_b);
            }

            mb_set_si(&rem, 0);
            for (int k = 0; k < S7_NK; k++) {
                mcb_abs_up(&ab_p, &pw[k]);
                mcb_abs_up(&ab_v, &inv_z[k]);
                mb_mul(&t1, &d_b, &ab_v);
                mb_sub(&den_g, &one, &t1);
                iv_t iden;
                iv_init(&iden);
                mb_to_iv(&iden, &den_g);
                iv_require(mpfr_sgn(iden.lo) > 0, "contour Taylor geometric ratio >= 1");
                iv_clear(&iden);
                mb_mul(&t1, &two, &ab_p);
                mb_mul(&t1, &t1, &dd);
                mb_div(&term_g, &t1, &den_g);
                mb_add(&rem, &rem, &term_g);
            }
            mb_sub(&t1, &m_b, &d_b);
            mb_mul(&t1, &t1, &ct->tau[i]);
            mb_neg(&t1, &t1);
            mb_exp(&t1, &t1);
            mb_mul(&t2, &ct->tau[i], &d_b);
            {
                iv_t it2, ipw;
                iv_init(&it2); iv_init(&ipw);
                mb_to_iv(&it2, &t2);
                iv_pow_ui(&ipw, &it2, (unsigned long)ORD);
                mb_from_iv(&t2, &ipw);
                iv_clear(&it2); iv_clear(&ipw);
            }
            mb_mul(&t1, &t1, &t2);
            mb_div(&t1, &t1, &fac24);
            mb_abs_up(&t1, &t1);
            mb_add(&rem, &rem, &t1);

            mb_add(&t2, &one, &m_b);
            mb_div(&t1, &d_b, &t2);
            mb_sub(&den_g, &one, &t1);
            mb_abs_up(&ab_p, &q_b);
            mb_mul(&t1, &ci_abs, &ab_p);
            mb_mul(&t1, &t1, &dd);
            mb_div(&t1, &t1, &den_g);
            mb_add(&rem, &rem, &t1);

            mb_add(&hb, &hb, &rem);
            mb_add(&hp, &hp, &rem);
            mb_up_point(&hb, &hb);
            mb_up_point(&hp, &hp);

            if (mpfr_greater_p(hb.mid, s0.mid)) mb_set(&s0, &hb);
            mb_add(&t1, &x1_b, &one);
            mb_mul(&t2, &hb, &t1);
            mb_up_point(&t2, &t2);
            if (mpfr_greater_p(t2.mid, s1.mid)) mb_set(&s1, &t2);
            mb_mul(&t2, &hp, &x1_b);
            mb_mul(&t2, &t2, &t1);
            mb_up_point(&t2, &t2);
            if (mpfr_greater_p(t2.mid, s2.mid)) mb_set(&s2, &t2);
        }

        mb_set_d_exact(&Xb, ed[ned - 1]);
        mb_set_si(&mom, 0);
        mb_set_si(&rest, 0);
        for (int k = 0; k < S7_NK; k++) {
            mb_sub(&zt.re, &one, &ct->Z[k].re);
            mb_neg(&zt.im, &ct->Z[k].im);
            mcb_mul(&c_tmp, &ck[k], &zt);
            mb_fma(&mom, &two, &c_tmp.re);
            mcb_mul(&zt, &c_tmp, &ct->Z[k]);
            mcb_abs_up(&ab_p, &zt);
            mcb_abs_up(&ab_v, &ct->Z[k]);
            mb_div(&t1, &ab_v, &Xb);
            mb_sub(&den_g, &one, &t1);
            mb_mul(&t1, &two, &ab_p);
            mb_div(&t1, &t1, &den_g);
            mb_add(&rest, &rest, &t1);
        }
        mb_abs_up(&mom, &mom);
        mb_div(&t1, &rest, &Xb);
        mb_add(&tail2, &mom, &t1);
        mb_add(&t1, &Xb, &one);
        mb_mul(&t1, &t1, &Xb);
        mb_mul(&t2, &ct->tau[i], &Xb);
        mb_neg(&t2, &t2);
        mb_exp(&t2, &t2);
        mb_fma(&tail2, &t1, &t2);
        mb_up_point(&tail2, &tail2);

        mb_div(&t1, &tail2, &Xb);
        mb_add(&tail1, &ci_abs, &t1);
        mb_up_point(&tail1, &tail1);

        mb_div(&t1, &tail1, &Xb);
        mb_up_point(&t1, &t1);
        if (mpfr_greater_p(t1.mid, s0.mid)) mb_set(&s0, &t1);
        mb_div(&t1, &one, &Xb);
        mb_add(&t1, &one, &t1);
        mb_mul(&t1, &tail1, &t1);
        mb_up_point(&t1, &t1);
        if (mpfr_greater_p(t1.mid, s1.mid)) mb_set(&s1, &t1);
        if (mpfr_greater_p(tail2.mid, s2.mid)) mb_set(&s2, &tail2);

        mb_set(&ct->S0[i], &s0);
        mb_set(&ct->S1[i], &s1);
        mb_set(&ct->S2[i], &s2);
        iv_require(mpfr_cmp_d(s0.mid, 1.0e-8) < 0, "S0 contour cap > 1e-8");
        iv_require(mpfr_cmp_d(s1.mid, 1.0e-7) < 0, "S1 contour cap > 1e-7");
        iv_require(mpfr_cmp_d(s2.mid, 2.0e-6) < 0, "S2 contour cap > 2e-6");
        iv_require(mpfr_cmp_d(ct->cinf[i].mid, 1.0e-9) < 0, "cinf contour cap > 1e-9");
    }

    int cap_te = 512, nte = 1;
    double *ted = (double *)malloc((size_t)cap_te * sizeof(double));
    iv_require(ted != NULL, "malloc ted");
    ted[0] = 0.0;
    while (ted[nte - 1] < 200.0) {
        double step = 0.03 * ted[nte - 1];
        if (step < 0.05) step = 0.05;
        if (nte >= cap_te) {
            cap_te *= 2;
            ted = (double *)realloc(ted, (size_t)cap_te * sizeof(double));
            iv_require(ted != NULL, "realloc ted");
        }
        ted[nte] = ted[nte - 1] + step;
        nte++;
    }

    const long sg_nums[4] = {1, 1, 3, 1};
    const long sg_dens[4] = {50, 10, 10, 2};
    mb_t sg_b, co[25], bd, pr_b, c0_b, q_al;
    mb_init(&sg_b); mb_init(&bd); mb_init(&pr_b); mb_init(&c0_b); mb_init(&q_al);
    for (int k = 0; k <= ORD; k++) mb_init(&co[k]);

    for (int si = 0; si < 4; si++) {
        mb_set_frac_si(&sg_b, sg_nums[si], sg_dens[si]);
        mb_set_si(&s0, 0);
        for (int e = 0; e + 1 < nte; e++) {
            double mid_d = 0.5 * (ted[e] + ted[e + 1]);
            double rad_d = 0.5 * (ted[e + 1] - ted[e]) * (1.0 + 1.0e-13);
            mb_set_d_exact(&m_b, mid_d);
            mb_set_d_exact(&d_b, rad_d);
            mb_sub(&t1, &m_b, &d_b); mb_set_d_exact(&c0_b, ted[e]);
            iv_require(mb_le_cert(&t1, &c0_b), "time_err panel left coverage");
            mb_add(&t1, &m_b, &d_b); mb_set_d_exact(&c0_b, ted[e + 1]);
            iv_require(mb_le_cert(&c0_b, &t1), "time_err panel right coverage");
            for (int k = 0; k <= ORD; k++) mb_set_si(&co[k], 0);
            mb_set_si(&bd, 0);

            for (int j = 0; j < 8; j++) {
                mb_sub(&q_al, &ct->tau[j], &sg_b);
                mb_mul(&t1, &q_al, &m_b);
                mb_neg(&t1, &t1);
                mb_exp(&ex, &t1);
                mb_set_si(&pr_b, 0);
                for (int k = 0; k < ORD; k++) {
                    mb_mul(&c0_b, &ct->omt[j], &ex);
                    mb_fma(&co[k], &m_b, &c0_b);
                    mb_add(&co[k], &co[k], &pr_b);
                    mb_set(&pr_b, &c0_b);
                    mb_set_si(&k_div, -(k + 1));
                    mb_div(&t1, &q_al, &k_div);
                    mb_mul(&ex, &ex, &t1);
                }
                mb_abs_up(&t1, &q_al);
                mb_mul(&t1, &t1, &d_b);
                {
                    iv_t it1, ipw;
                    iv_init(&it1); iv_init(&ipw);
                    mb_to_iv(&it1, &t1);
                    iv_pow_ui(&ipw, &it1, (unsigned long)ORD);
                    mb_from_iv(&t1, &ipw);
                    iv_clear(&it1); iv_clear(&ipw);
                }
                mb_mul(&t1, &t1, &ct->omt[j]);
                mb_div(&t1, &t1, &fac24);
                mb_sub(&t2, &m_b, &d_b);
                mb_mul(&t2, &t2, &q_al);
                mb_neg(&t2, &t2);
                mb_exp(&t2, &t2);
                mb_mul(&t1, &t1, &t2);
                mb_set_si(&k_div, ORD);
                mb_div(&t2, &k_div, &q_al);
                mb_add(&t2, &t2, &m_b);
                mb_add(&t2, &t2, &d_b);
                mb_fma(&bd, &t1, &t2);
            }

            for (int end_i = 0; end_i < 2; end_i++) {
                long end_tau = (end_i == 0) ? 1L : 4L;
                long sgn_v = (end_i == 0) ? -1L : 1L;
                mb_set_si(&t1, end_tau);
                mb_sub(&q_al, &t1, &sg_b);
                mb_mul(&t1, &q_al, &m_b);
                mb_neg(&t1, &t1);
                mb_exp(&ex, &t1);
                for (int k = 0; k < ORD; k++) {
                    if (sgn_v < 0) mb_sub(&co[k], &co[k], &ex);
                    else mb_add(&co[k], &co[k], &ex);
                    mb_set_si(&k_div, -(k + 1));
                    mb_div(&t1, &q_al, &k_div);
                    mb_mul(&ex, &ex, &t1);
                }
                mb_mul(&t1, &q_al, &d_b);
                {
                    iv_t it1, ipw;
                    iv_init(&it1); iv_init(&ipw);
                    mb_to_iv(&it1, &t1);
                    iv_pow_ui(&ipw, &it1, (unsigned long)ORD);
                    mb_from_iv(&t1, &ipw);
                    iv_clear(&it1); iv_clear(&ipw);
                }
                mb_div(&t1, &t1, &fac24);
                mb_sub(&t2, &m_b, &d_b);
                mb_mul(&t2, &t2, &q_al);
                mb_neg(&t2, &t2);
                mb_exp(&t2, &t2);
                mb_fma(&bd, &t1, &t2);
            }

            mb_set(&hb, &bd);
            mb_set_si(&dd, 1);
            for (int k = 0; k < ORD; k++) {
                mb_abs_up(&t1, &co[k]);
                mb_fma(&hb, &t1, &dd);
                mb_mul(&dd, &dd, &d_b);
            }
            mb_up_point(&hb, &hb);
            if (mpfr_greater_p(hb.mid, s0.mid)) mb_set(&s0, &hb);
        }

        mb_set_d_exact(&Xb, ted[nte - 1]);
        mb_set_si(&hb, 0);
        for (int j = 0; j < 8; j++) {
            mb_sub(&q_al, &ct->tau[j], &sg_b);
            mb_mul(&t1, &q_al, &Xb);
            mb_neg(&t1, &t1);
            mb_exp(&t1, &t1);
            mb_mul(&t1, &t1, &Xb);
            mb_fma(&hb, &ct->omt[j], &t1);
        }
        mb_sub(&q_al, &one, &sg_b);
        mb_mul(&t1, &q_al, &Xb);
        mb_neg(&t1, &t1);
        mb_exp(&t1, &t1);
        mb_fma(&hb, &two, &t1);
        mb_up_point(&hb, &hb);
        if (mpfr_greater_p(hb.mid, s0.mid)) mb_set(&s0, &hb);
        mb_set(&ct->time_err[si], &s0);
        iv_require(mpfr_cmp_d(s0.mid, 1.0e-8) < 0, "time_err > 1e-8");
    }

    for (int k = 0; k <= ORD; k++) mb_clear(&co[k]);
    mb_clear(&sg_b); mb_clear(&bd); mb_clear(&pr_b); mb_clear(&c0_b); mb_clear(&q_al);
    free(ted);
    free(ed);

    for (int k = 0; k < S7_NK; k++) { mcb_clear(&ck[k]); mcb_clear(&pw[k]); mcb_clear(&inv_z[k]); }
    mcb_clear(&zt); mcb_clear(&c_tmp);
    mb_clear(&fac24);
    mb_clear(&ci); mb_clear(&ci_abs); mb_clear(&m_b); mb_clear(&d_b); mb_clear(&ex);
    mb_clear(&q_b); mb_clear(&dd); mb_clear(&hb); mb_clear(&hp); mb_clear(&r_sum);
    mb_clear(&rem); mb_clear(&x1_b); mb_clear(&s0); mb_clear(&s1); mb_clear(&s2);
    mb_clear(&ab_p); mb_clear(&ab_v); mb_clear(&den_g); mb_clear(&term_g);
    mb_clear(&Xb); mb_clear(&mom); mb_clear(&rest); mb_clear(&tail2); mb_clear(&tail1);
    mb_clear(&k_div);
    for (int i = 0; i < 8; i++) { mb_clear(&gx8[i]); mb_clear(&gw8[i]); }
    mb_clear(&ln4_h); mb_clear(&four_b);
    mb_clear(&pi_b); mb_clear(&al); mb_clear(&h); mb_clear(&mu);
    mb_clear(&ca); mb_clear(&sa); mb_clear(&xk); mb_clear(&chx); mb_clear(&shx);
    mb_clear(&one); mb_clear(&two); mb_clear(&pre); mb_clear(&t1); mb_clear(&t2);
}

#endif /* G2_STEP07_CONTOUR_MPFR_H */
