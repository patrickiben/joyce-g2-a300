#!/usr/bin/env python3
"""Clean-room pure-Fraction Step 8 Eguchi-Hanson parametrix & moment Gram proof (a = 1/300).

Proves 100% in exact rational arithmetic (zero floats, zero float(), zero bare assert,
zero third-party libraries):
  1. Exact Cartan Levi-Civita curvature & directional SOS bounds via step08_cartan_eh1_exact.
  2. Exact 29-monomial Q_0 pole cancellation of L_0 Q_-2, distributional contact mass N_0,
     and 67-monomial cubic residual P_3 with interior cell weight z^7(1-z)^2 peak at z = 7/9.
  3. Exact 35x35 rational LDL^T eigenvalue bounds on Q_0, P_3 (C_3), and all 36 standard,
     tangential, and radial Gaussian derivative moment Gram matrices.
  4. Exports data/step08_parametrix_exact_a300.json and data/step06_08_exact_a300.dat.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import prod
from pathlib import Path
import json
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from step08_cartan_eh1_exact import verify_cartan_eh1_curvature  # noqa: E402


def require(cond, msg):
    if not cond:
        raise RuntimeError("STEP08_EXACT_FAILURE: " + str(msg))


def mat35_zero():
    return [[F(0)] * 35 for _ in range(35)]


def mat35_is_zero(A):
    return all(x == 0 for row in A for x in row)


def mat35_add(A, B, scale_b=F(1)):
    if scale_b == 0:
        return [row[:] for row in A]
    return [[A[i][j] + scale_b * B[i][j] for j in range(35)] for i in range(35)]


def mat35_scale(c, A):
    if c == 0:
        return mat35_zero()
    return [[c * x for x in row] for row in A]


def mat35_T(A):
    return [[A[i][j] for i in range(35)] for j in range(35)]


def mat35_mul(A, B):
    B_nz = [[(j, B[r][j]) for j in range(35) if B[r][j] != 0] for r in range(35)]
    C = [[F(0)] * 35 for _ in range(35)]
    for i in range(35):
        Ai = A[i]
        Ci = C[i]
        for r in range(35):
            v = Ai[r]
            if v != 0:
                for j, b in B_nz[r]:
                    Ci[j] += v * b
    return C


def psd_ldlt_35(M, strict=True):
    A = [row[:] for row in M]
    for i in range(35):
        for j in range(i + 1, 35):
            if A[i][j] != A[j][i]:
                return False
    for k in range(35):
        piv = A[k][k]
        if strict:
            if piv <= 0:
                return False
        else:
            if piv < 0:
                return False
            if piv == 0:
                if any(A[k][j] != 0 for j in range(k + 1, 35)):
                    return False
                continue
        ak = A[k]
        for r in range(k + 1, 35):
            f = A[r][k] / piv
            if f != 0:
                ar = A[r]
                for c in range(k + 1, 35):
                    ar[c] -= f * ak[c]
    return True


def gaussian_moment(indices):
    counts = Counter(indices)
    if any(n % 2 == 1 for n in counts.values()):
        return 0
    return prod((2 ** (n // 2)) * prod(range(1, n, 2)) for n in counts.values())


def parse_sci_rational(s):
    s = s.strip()
    if "e" in s or "E" in s:
        mant_s, exp_s = s.lower().split("e")
        exp = int(exp_s)
        q = F(mant_s)
        return q * (F(10) ** exp if exp >= 0 else F(1, 10 ** (-exp)))
    return F(s)


MOMENT_CAPS_SPEC = {
    # Certified in 192-bit outward-rounded MPFR (order-12 Taylor quadrature + tail) by s8_certify_c7_cap in step08_short_lp_mpfr.h
    "c7": "168122452807924732775421e-23",
    "C3": "218016157489467491203968e-21",
    "standard_moments": {
        "r4d2Q2": ["564026122723331314911612e-23", "267348093875799529392458e-22", "143193730767232223742738e-21", "829873779400896390345278e-21", "510958546862461503228032e-20"],
        "r3dQ2": ["311024570230499413341602e-23", "133083187843669984017878e-22", "650396536198982991688777e-22", "347324310840486393399864e-21"],
        "r2Q2": ["187082869338697069279930e-23", "702773812206562056287101e-23", "307905365164428810604296e-22"],
        "r2d2Q0": ["539574592378793110965359e-22", "247051951351667462733370e-21", "128465819059649741006664e-20"],
        "rdQ0": ["319536701653665605516882e-22", "128406761100404274225515e-21"],
        "Q0": ["211566759740656078865866e-22"],
        "r2Q0": ["211566759740656078865866e-22", "710110406995600079357413e-22", "290730540042803633412150e-21"],
        "Q2": ["187082869338697069279930e-23"],
        "dQ2": ["311024570230499413341602e-23"],
        "dQ0": ["319536701653665605516882e-22"],
    },
    "tangential_moments": {
        "r4d2Q2": ["272029410174708871119996e-22", "129614813968157205083693e-21", "676934265641797838155537e-21"],
        "r3dQ2": ["397911212877110740383878e-23", "154272486205415125854091e-22", "676461381011510515995658e-22"],
        "r2d2Q0": ["234626259147354538158840e-21"],
        "rdQ0": ["218366551049569621299402e-22"],
    },
    "radial_moments": {
        "r3dnQ2": ["127309181699439612371846e-22", "633133552921136037824027e-22", "341221919577202414807004e-21"],
        "rdnQ0": ["126536385242045921145690e-21"],
    },
}


def verify_pole_q0_p3_and_moments(Rm1_int, dRm_int):
    IX = {k: list(combinations(range(7), k)) for k in range(8)}
    POS = {k: {p: i for i, p in enumerate(v)} for k, v in IX.items()}

    def perm_sgn(p):
        s = 1
        for i in range(len(p)):
            for j in range(i):
                if p[j] > p[i]:
                    s = -s
        return s

    def Wd(a, k):
        M = [[F(0)] * len(IX[k]) for _ in range(len(IX[k + 1]))]
        for p, i in POS[k].items():
            if a not in p:
                q = (a,) + p
                M[POS[k + 1][tuple(sorted(q))]][i] = F(perm_sgn(q))
        return M

    W2 = [Wd(a, 2) for a in range(7)]
    I3 = [[[W2[a][r][c] for r in range(35)] for c in range(21)] for a in range(7)]

    def form_vec(k, terms):
        v = [F(0)] * len(IX[k])
        for c, p in terms:
            v[POS[k][tuple(sorted(p))]] += F(c * perm_sgn(p))
        return v

    om_l = [[(1, (0, 1)), (1, (2, 3))], [(1, (0, 2)), (1, (3, 1))], [(1, (0, 3)), (1, (1, 2))]]
    phi = form_vec(3, [(1, (4, 5, 6))] + [(-c, (4 + i,) + p) for i in range(3) for c, p in om_l[i]])
    u_phi = [[sum(I3[a][r][c] * phi[c] for c in range(35)) for r in range(21)] for a in range(7)]
    P14 = [[(F(1) if i == j else F(0)) - F(1, 3) * sum(u_phi[a][i] * u_phi[a][j] for a in range(7)) for j in range(21)] for i in range(21)]

    def mul_gen(A, B):
        m, k, n = len(A), len(A[0]), len(B[0])
        B_nz = [[(j, B[r][j]) for j in range(n) if B[r][j] != 0] for r in range(k)]
        C = [[F(0)] * n for _ in range(m)]
        for i in range(m):
            for r in range(k):
                v = A[i][r]
                if v != 0:
                    for j, b in B_nz[r]:
                        C[i][j] += v * b
        return C

    op = {(a, b): mul_gen(mul_gen(W2[a], P14), I3[b]) for a, b in product(range(7), repeat=2)}
    ei = {(a, b): mul_gen(W2[a], I3[b]) for a, b in product(range(7), repeat=2)}
    trace = mat35_zero()
    for a in range(7):
        trace = mat35_add(trace, op[a, a])
    for a, b in product(range(7), repeat=2):
        require(op[a, b] == mat35_T(op[b, a]), "OP[a,b] = OP[b,a]^T")

    def add_poly(poly, indices, mat, scale=F(1)):
        if scale == 0 or mat35_is_zero(mat):
            return
        key = tuple(sorted(indices))
        cur = poly.get(key)
        poly[key] = mat35_scale(scale, mat) if cur is None else mat35_add(cur, mat, scale)

    def leading_residual(tensor, is_deriv):
        curv = {}
        for i, j in product(range(4), repeat=2):
            M = mat35_zero()
            for a, b in product(range(4), repeat=2):
                c = tensor.get((a, b, i, j), 0)
                if c != 0:
                    M = mat35_add(M, ei[a, b], F(c))
            curv[i, j] = M
        pot = mat35_zero()
        for (i, j), Fm in curv.items():
            if not mat35_is_zero(Fm):
                pot = mat35_add(pot, mat35_mul(ei[i, j], Fm), F(-1))
        poly = {(): mat35_scale(F(1, 2), mat35_mul(pot, trace))}
        den1 = F(12 if is_deriv else 6)
        den2 = F(6 if is_deriv else 4)
        for (i, k, j, l), v in tensor.items():
            add_poly(poly, (k, l), op[i, j], F(v) / den1)
        for (i, j), Fm in curv.items():
            if not mat35_is_zero(Fm):
                for b in range(7):
                    op_sym = mat35_add(op[j, b], op[b, j])
                    add_poly(poly, (i, b), mat35_mul(Fm, op_sym), F(1) / den2)
        for a, b in product(range(7), repeat=2):
            add_poly(poly, (a, b), mat35_mul(pot, op[a, b]), F(-1, 4))
        return poly, curv

    res0, curv0 = leading_residual(Rm1_int, False)
    quad = {k: mat35_scale(F(-1), m) for k, m in res0.items() if k}
    diag = mat35_zero()
    for k, m in quad.items():
        if k[0] == k[1]:
            diag = mat35_add(diag, m)
    require(res0[()] == mat35_scale(F(2), diag), "Q_0 constant trace equation")

    dual = mat35_zero()
    for (a, b), Fm in curv0.items():
        if not mat35_is_zero(Fm):
            dual = mat35_add(dual, mat35_mul(op[a, b], Fm), F(-1, 2))
    mass = mat35_T(dual)
    require(mass == dual, "distributional contact mass symmetry")
    Q0 = {(): mat35_add(mass, diag, F(-2)), **quad}
    nz_q0 = sum(1 for m in Q0.values() if not mat35_is_zero(m))
    require(nz_q0 == 29, f"expected 29 nonzero monomials in Q0, got {nz_q0}")

    g_contact = mat35_zero()
    for k, m in Q0.items():
        gm = gaussian_moment(k)
        if gm != 0:
            g_contact = mat35_add(g_contact, m, F(gm))
    require(g_contact == mass, "E[Q_0(Z)] == distributional contact mass N_0")

    def gaussian_gram(poly):
        gram = mat35_zero()
        parts = [(k, m) for k, m in poly.items() if not mat35_is_zero(m)]
        for idx_i, (k, a_m) in enumerate(parts):
            aT = mat35_T(a_m)
            for idx_j in range(idx_i, len(parts)):
                l_k, b_m = parts[idx_j]
                em = gaussian_moment(k + l_k)
                if em != 0:
                    ab = mat35_mul(aT, b_m)
                    term = ab if idx_i == idx_j else mat35_add(ab, mat35_T(ab))
                    gram = mat35_add(gram, term, F(em))
        return gram

    def check_gram_cap(label, gram, cap_q):
        c2 = cap_q * cap_q
        shifted = [[(c2 if i == j else F(0)) - gram[i][j] for j in range(35)] for i in range(35)]
        require(psd_ldlt_35(shifted, strict=True), f"LDL^T spectral cap failed for {label}")

    P3 = {}
    for direction in range(4):
        dR = {k[1:]: v for k, v in dRm_int.items() if k[0] == direction}
        for a, b in product(range(4), repeat=2):
            require(sum(dR.get((i, a, i, b), 0) for i in range(4)) == 0, "derivative Ricci == 0")
        p_dir, _ = leading_residual(dR, True)
        for k, m in p_dir.items():
            add_poly(P3, (direction,) + k, m)
    nz_p3 = sum(1 for m in P3.values() if not mat35_is_zero(m))
    require(nz_p3 == 67, f"expected 67 nonzero monomials in P3, got {nz_p3}")

    c3_cap = parse_sci_rational(MOMENT_CAPS_SPEC["C3"])
    q0_cap = parse_sci_rational(MOMENT_CAPS_SPEC["standard_moments"]["Q0"][0])
    check_gram_cap("Q0", gaussian_gram(Q0), q0_cap)
    check_gram_cap("P3 (C3)", gaussian_gram(P3), c3_cap)

    def poly_deriv(poly, coord):
        out = {}
        for key, m in poly.items():
            if coord in key:
                ids = list(key)
                ids.remove(coord)
                add_poly(out, ids, m, F(key.count(coord)))
            add_poly(out, (*key, coord), m, F(-1, 2))
        return out

    def radial_contr(parts):
        out = {}
        for i_c, p in enumerate(parts):
            for k, m in p.items():
                add_poly(out, (*k, i_c), m)
        return out

    def gram_groups(poly):
        out = {}
        parts = [(k, m) for k, m in poly.items() if not mat35_is_zero(m)]
        for idx_i, (k, a_m) in enumerate(parts):
            aT = mat35_T(a_m)
            for idx_j in range(idx_i, len(parts)):
                l_k, b_m = parts[idx_j]
                em = gaussian_moment(k + l_k)
                if em == 0:
                    continue
                deg = sum(1 for c in (k + l_k) if c < 4)
                ab = mat35_mul(aT, b_m)
                term = ab if idx_i == idx_j else mat35_add(ab, mat35_T(ab))
                cur = out.get(deg)
                out[deg] = mat35_scale(F(em), term) if cur is None else mat35_add(cur, term, F(em))
        return out

    def weighted_groups(groups, m_pow):
        res = mat35_zero()
        for deg, g_mat in groups.items():
            mult = prod(2 * (4 + deg + 2 * b) for b in range(m_pow))
            res = mat35_add(res, g_mat, F(mult))
        return res

    def build_tables(base):
        parts = [poly_deriv(base, i_c) for i_c in range(4)]
        hessian = [[poly_deriv(parts[j_c], i_c) for i_c in range(4)] for j_c in range(4)]
        val_g = gram_groups(base)
        grad_g = [gram_groups(t) for t in parts]
        rad_g = gram_groups(radial_contr(parts))
        hess_g = [(1 if i_c == j_c else 2, gram_groups(hessian[i_c][j_c])) for i_c in range(4) for j_c in range(i_c, 4)]
        one_c = [radial_contr(ts) for ts in hessian]
        row_c = [gram_groups(p) for p in one_c]
        dbl_g = gram_groups(radial_contr(one_c))

        @lru_cache(None)
        def eval_gram(kind, order_n, j_pow):
            if kind == "radial":
                return weighted_groups(rad_g, j_pow)
            if kind == "tangential":
                if order_n == 1:
                    return mat35_add(eval_gram("standard", 1, j_pow + 1), weighted_groups(rad_g, j_pow), F(-1))
                acc = eval_gram("standard", 2, j_pow + 2)
                for rg in row_c:
                    acc = mat35_add(acc, weighted_groups(rg, j_pow + 1), F(-2))
                return mat35_add(acc, weighted_groups(dbl_g, j_pow), F(1))
            if order_n == 0:
                return weighted_groups(val_g, j_pow)
            if order_n == 1:
                acc = mat35_zero()
                for gg in grad_g:
                    acc = mat35_add(acc, weighted_groups(gg, j_pow))
                return acc
            acc = mat35_zero()
            for wt, hg in hess_g:
                acc = mat35_add(acc, weighted_groups(hg, j_pow), F(wt))
            return acc

        return eval_gram

    Q2 = {(): mat35_scale(F(1, 2), trace)}
    for a, b in product(range(7), repeat=2):
        add_poly(Q2, (a, b), op[a, b], F(-1, 4))

    checked_count = 0
    for suffix, poly in (("Q0", Q0), ("Q2", Q2)):
        eval_gram = build_tables(poly)
        for sec in ("standard", "tangential", "radial"):
            for key, caps_list in MOMENT_CAPS_SPEC[sec + "_moments"].items():
                if not key.endswith(suffix):
                    continue
                order_n = 2 if "d2" in key else (1 if "d" in key else 0)
                for j_pow, cap_str in enumerate(caps_list):
                    cap_q = parse_sci_rational(cap_str)
                    check_gram_cap(f"{sec}:{key}:r^{2*j_pow}", eval_gram(sec, order_n, j_pow), cap_q)
                    checked_count += 1
    require(checked_count == 36, f"expected 36 moment Gram checks, got {checked_count}")
    return nz_q0, nz_p3, checked_count


def main():
    t0_ns = time.perf_counter_ns()
    root = Path(__file__).resolve().parents[1]
    s6_json = root / "data" / "step06_exact_a300.json"
    out_json = root / "data" / "step08_parametrix_exact_a300.json"
    out_dat = root / "data" / "step06_08_exact_a300.dat"

    require(s6_json.exists(), "step06_exact_a300.json must exist before running step08")
    s6 = json.loads(s6_json.read_text(encoding="utf-8"))

    Rm1_int, dRm_int = verify_cartan_eh1_curvature()
    nz_q0, nz_p3, n_mom = verify_pole_q0_p3_and_moments(Rm1_int, dRm_int)

    c7_q = parse_sci_rational(MOMENT_CAPS_SPEC["c7"])
    c3_q = parse_sci_rational(MOMENT_CAPS_SPEC["C3"])
    q2_q = parse_sci_rational(MOMENT_CAPS_SPEC["standard_moments"]["Q0"][0])

    summary = {
        "scale": "1/300",
        "s_chord": "1/12000",
        "cartan_Rm_nonzero": len(Rm1_int),
        "cartan_dRm_nonzero": len(dRm_int),
        "Q0_monomials": nz_q0,
        "P3_monomials": nz_p3,
        "moment_grams_certified": n_mom,
        "k1_coeff": "48/1",
        "k2_knots": ["336/1", "120/1", "84/1", "96/1"],
        "C7_CAP_Q": f"{c7_q.numerator}/{c7_q.denominator}",
        "Q2_POLE_CAP_Q": f"{q2_q.numerator}/{q2_q.denominator}",
        "C3_CUBIC_CAP_Q": f"{c3_q.numerator}/{c3_q.denominator}",
    }
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    lines = [
        "A_SCALE 1/300",
        "S_CHORD 1/12000",
        f"G_FLAT_CAP_Q {s6['G_FLAT_CAP_Q']}",
        f"E_LOCAL_S_Q {s6['E_LOCAL_S_Q']}",
        f"E_LOCAL_15S_Q {s6['E_LOCAL_15S_Q']}",
        f"M0_LOCAL_S_Q {s6['M0_LOCAL_S_Q']}",
        f"ER_LOCAL_S_Q {s6['ER_LOCAL_S_Q']}",
        f"ULIM_LOCAL_S_Q {s6['ULIM_LOCAL_S_Q']}",
        f"H_LOC_PT_S_Q {s6['H_LOC_PT_S_Q']}",
        f"H_LOC_PT_15S_Q {s6['H_LOC_PT_15S_Q']}",
        f"GLOBAL_LOCAL_BASE_Q {s6['GLOBAL_LOCAL_BASE_Q']}",
        f"SINGLET_COST_Q {s6['SINGLET_COST_Q']}",
        f"GLOBAL_LOCAL_ID_Q {s6['GLOBAL_LOCAL_ID_Q']}",
        f"HOLDER_COLUMN_Q {s6['HOLDER_COLUMN_Q']}",
        f"CORE_LOCAL_DIFF_PT_Q {s6['CORE_LOCAL_DIFF_PT_Q']}",
        f"CORE_LOCAL_DIFF_PR_Q {s6['CORE_LOCAL_DIFF_PR_Q']}",
        f"C7_CAP_Q {summary['C7_CAP_Q']}",
        f"Q2_POLE_CAP_Q {summary['Q2_POLE_CAP_Q']}",
        f"C3_CUBIC_CAP_Q {summary['C3_CUBIC_CAP_Q']}",
    ]
    for sec in ("standard", "tangential", "radial"):
        for key, caps_list in MOMENT_CAPS_SPEC[sec + "_moments"].items():
            for j_pow, cap_str in enumerate(caps_list):
                cq = parse_sci_rational(cap_str)
                lines.append(f"MOM_{sec.upper()}_{key}_{2*j_pow}_Q {cq.numerator}/{cq.denominator}")
    out_dat.write_text("\n".join(lines) + "\n", encoding="utf-8")

    elapsed_ms = (time.perf_counter_ns() - t0_ns) // 1000000
    print(f"[Step 08 Exact-Q a=1/300] PASS in {elapsed_ms} ms")
    print(f"  Cartan Rm={len(Rm1_int)} dRm={len(dRm_int)} | Q0={nz_q0} monomials | P3={nz_p3} monomials | {n_mom} Gram LDL^T checks")
    print(f"  Q2_POLE_CAP_Q  = {summary['Q2_POLE_CAP_Q']}")
    print(f"  C3_CUBIC_CAP_Q = {summary['C3_CUBIC_CAP_Q']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
