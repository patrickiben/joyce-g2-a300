#!/usr/bin/env python3
"""Clean-room pure-Fraction Step 6 proof at a = 1/300, s = 1/12000.

Proves 100% in exact rational arithmetic (zero floats, zero float(), zero bare assert,
zero third-party libraries):
  1. 21x21 G2 two-form operator Tm^2 = Tm + 2 I_21, exact projector P_14 = (2 I_21 - Tm)/3
     with rank 14 and P_14(iota_v phi_0) = 0 for all v in R^7.
  2. 35x35 Calderon-Zygmund contact operator T_0 = sum_i e^i ^ P_14 iota_i satisfying
     T_0 (T_0 - I_35) (T_0 - (7/3) I_35) = 0 and tr(T_0) = 70.
  3. Exact S^6 spherical fourth-moment Gram identities via rational LDL^T:
       (784/81) I_35 - mean_{S^6} S(n)^2 >= 0,
       (9800/99) I_35 - mean_{S^6} D_e^2 >= 0.
  4. Zero-float integer Jacobi eigensolver + exact 35x35 rational LDL^T positive-semidefiniteness
     proof over 128 panels on [0, 1] certifying the flat tapered-ball pair constant
       G_flat = B + F <= 1043397 / 100000 (10.43397).
  5. Exact rational driven local-ball geometric staircase at bolt scale a = 1/300 and
     chord scale s = 1/12000 (s/a = 1/40), certifying coercivity and local errors e(s) and e(3s/2)
     using certified Phase 1 exterior caps from data/step02_jets_a300.dat.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import json
import sys
import time


def require(cond, msg):
    if not cond:
        raise RuntimeError("STEP06_EXACT_FAILURE: " + str(msg))


def rat_sqrt_bound(x, upper=True, scale=10**36):
    x = F(x)
    require(x >= 0, "rat_sqrt_bound requires x >= 0")
    n = isqrt((x.numerator * scale * scale) // x.denominator)
    r = F(n, scale)
    if upper and r * r < x:
        r = F(n + 1, scale)
    if not upper and r * r > x:
        r = F(n - 1, scale)
    if upper:
        require(r * r >= x, "upper sqrt soundness")
    else:
        require(r * r <= x, "lower sqrt soundness")
    return r


def perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i):
            if p[j] > p[i]:
                s = -s
    return s


def matmul_int(A, B):
    BT = list(zip(*B))
    return [[sum(ai * bi for ai, bi in zip(row, col)) for col in BT] for row in A]


def matT(A):
    return [list(col) for col in zip(*A)]


def psd_ldlt_exact(M, strict=False):
    n = len(M)
    A = [[F(x) for x in row] for row in M]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False
    for k in range(n):
        piv = A[k][k]
        if strict:
            if piv <= 0:
                return False
        else:
            if piv < 0:
                return False
            if piv == 0:
                if any(A[k][j] != 0 for j in range(k + 1, n)):
                    return False
                continue
        ak = A[k]
        for r in range(k + 1, n):
            f = A[r][k] / piv
            if f != 0:
                ar = A[r]
                for c in range(k + 1, n):
                    ar[c] -= f * ak[c]
    return True


def sphere_moment(idx, dim):
    counts = {}
    for x in idx:
        counts[x] = counts.get(x, 0) + 1
    if any(v % 2 == 1 for v in counts.values()):
        return F(0)
    num = 1
    for v in counts.values():
        for k in range(1, v, 2):
            num *= k
    den = 1
    for k in range(len(idx) // 2):
        den *= dim + 2 * k
    return F(num, den)


def jacobi_sym_int(M_in, scale_s, sweeps=8):
    d = len(M_in)
    A = [row[:] for row in M_in]
    V = [[scale_s if i == j else 0 for j in range(d)] for i in range(d)]
    for _ in range(sweeps):
        moved = False
        for p in range(d):
            for q in range(p + 1, d):
                apq = A[p][q]
                if -100 <= apq <= 100:
                    continue
                moved = True
                diff = A[q][q] - A[p][p]
                hyp = isqrt(diff * diff + 4 * apq * apq)
                den_t = (diff if diff >= 0 else -diff) + hyp
                t_num = 2 * apq if diff >= 0 else -2 * apq
                c_den = isqrt(den_t * den_t + 4 * apq * apq)
                c = (den_t * scale_s) // c_den
                s = (t_num * scale_s) // c_den
                for k in range(d):
                    if k != p and k != q:
                        akp = A[k][p]
                        akq = A[k][q]
                        np_val = (c * akp - s * akq) // scale_s
                        nq_val = (s * akp + c * akq) // scale_s
                        A[k][p] = np_val
                        A[p][k] = np_val
                        A[k][q] = nq_val
                        A[q][k] = nq_val
                app = A[p][p]
                aqq = A[q][q]
                A[p][p] = (c * c * app - 2 * c * s * apq + s * s * aqq) // (scale_s * scale_s)
                A[q][q] = (s * s * app + 2 * c * s * apq + c * c * aqq) // (scale_s * scale_s)
                A[p][q] = 0
                A[q][p] = 0
                for k in range(d):
                    vkp = V[k][p]
                    vkq = V[k][q]
                    V[k][p] = (c * vkp - s * vkq) // scale_s
                    V[k][q] = (s * vkp + c * vkq) // scale_s
        if not moved:
            break
    eigs = [A[i][i] for i in range(d)]
    cols = [[V[i][j] for i in range(d)] for j in range(d)]
    return eigs, cols


def certify_g2_cz_and_flat_pair():
    phi = {
        (0, 1, 2): 1, (0, 3, 4): 1, (0, 5, 6): 1,
        (1, 3, 5): 1, (1, 4, 6): -1, (2, 3, 6): -1, (2, 4, 5): -1,
    }
    psi = {}
    for t, v in phi.items():
        comp = tuple(i for i in range(7) if i not in t)
        psi[comp] = v * perm_sign(t + comp)

    pairs = list(combinations(range(7), 2))
    ip = {p: k for k, p in enumerate(pairs)}
    trips = list(combinations(range(7), 3))
    it = {t: k for k, t in enumerate(trips)}

    def psi_4(q):
        if len(set(q)) < 4:
            return 0
        return psi.get(tuple(sorted(q)), 0) * perm_sign(q)

    Tm = [[psi_4(a + b) for b in pairs] for a in pairs]
    T2 = matmul_int(Tm, Tm)
    for i in range(21):
        for j in range(21):
            require(T2[i][j] == Tm[i][j] + (2 if i == j else 0), "Tm^2 = Tm + 2 I_21")

    P3 = [[(2 if i == j else 0) - Tm[i][j] for j in range(21)] for i in range(21)]
    P3_sq = matmul_int(P3, P3)
    for i in range(21):
        for j in range(21):
            require(P3_sq[i][j] == 3 * P3[i][j], "P3^2 = 3 P3")
    require(sum(P3[i][i] for i in range(21)) == 42, "rank(P_14) = 14")

    for v in range(7):
        w = [0] * 21
        for t, c in phi.items():
            if v in t:
                idx = t.index(v)
                rem = tuple(x for x in t if x != v)
                w[ip[rem]] += c * ((-1) ** idx)
        pw = [sum(P3[i][j] * w[j] for j in range(21)) for i in range(21)]
        require(all(x == 0 for x in pw), "P_14 kills Lambda^2_7")

    def build_iota(j):
        M = [[0] * 35 for _ in range(21)]
        for t, k in it.items():
            if j in t:
                rem = tuple(y for y in t if y != j)
                M[ip[rem]][k] = (-1) ** t.index(j)
        return M

    io = [build_iota(j) for j in range(7)]
    ioT = [matT(M) for M in io]
    P3_io = [matmul_int(P3, io[j]) for j in range(7)]
    OP = [[matmul_int(ioT[i], P3_io[j]) for j in range(7)] for i in range(7)]
    OPT = [[matT(OP[i][j]) for j in range(7)] for i in range(7)]

    T3 = [[sum(OP[d][d][i][j] for d in range(7)) for j in range(35)] for i in range(35)]
    require(sum(T3[i][i] for i in range(35)) == 210, "tr(3 T_0) = 210")
    T3_m3 = [[T3[i][j] - (3 if i == j else 0) for j in range(35)] for i in range(35)]
    T3_m7 = [[T3[i][j] - (7 if i == j else 0) for j in range(35)] for i in range(35)]
    poly_T3 = matmul_int(matmul_int(T3, T3_m3), T3_m7)
    require(all(poly_T3[i][j] == 0 for i in range(35) for j in range(35)), "T_0(T_0-I)(T_0-7/3 I) = 0")

    S2 = [[0] * 35 for _ in range(35)]
    for a, b, c, e in product(range(7), repeat=4):
        w = sphere_moment((a, b, c, e), 7) * 63
        if w != 0:
            cw = int(49 * w)
            P = matmul_int(OPT[a][b], OP[c][e])
            for i in range(35):
                ri = S2[i]
                pi = P[i]
                for j in range(35):
                    ri[j] += cw * pi[j]
    T3sq = matmul_int(T3, T3)
    for i in range(35):
        for j in range(35):
            S2[i][j] -= 63 * T3sq[i][j]
    den_s2 = 2 * 63 * 9
    X_s2 = [[(F(784, 81) if i == j else F(0)) - F(S2[i][j] + S2[j][i], den_s2) for j in range(35)] for i in range(35)]
    require(psd_ldlt_exact(X_s2, strict=False), "784/81 I - mean_{S^6} S(n)^2 PSD")

    X00 = OP[0][0]
    Ya = [[[OP[0][a][i][j] + OP[a][0][i][j] for j in range(35)] for i in range(35)] for a in range(1, 7)]
    Qab = [[OP[a][b] for b in range(1, 7)] for a in range(1, 7)]
    QabT = [[OPT[a][b] for b in range(1, 7)] for a in range(1, 7)]
    Y2 = [[0] * 35 for _ in range(35)]
    for a in range(6):
        P = matmul_int(matT(Ya[a]), Ya[a])
        for i in range(35):
            for j in range(35):
                Y2[i][j] += P[i][j]
    Q1 = [[sum(Qab[a][a][i][j] for a in range(6)) for j in range(35)] for i in range(35)]
    Q2 = [[0] * 35 for _ in range(35)]
    for a, b, c, e in product(range(6), repeat=4):
        w = sphere_moment((a, b, c, e), 6) * 48
        if w != 0:
            cw = int(w)
            P = matmul_int(QabT[a][b], Qab[c][e])
            for i in range(35):
                ri = Q2[i]
                pi = P[i]
                for j in range(35):
                    ri[j] += cw * pi[j]

    def sym_prod(A, B):
        P = matmul_int(matT(A), B)
        return [[P[i][j] + P[j][i] for j in range(35)] for i in range(35)]

    TT = T3sq
    TX = sym_prod(T3, X00)
    XX = matmul_int(matT(X00), X00)
    TQ = sym_prod(T3, Q1)
    XQ = sym_prod(X00, Q1)

    def add_poly(P, k, M, coeff):
        if k not in P:
            P[k] = [[F(0)] * 35 for _ in range(35)]
        pk = P[k]
        for i in range(35):
            for j in range(35):
                pk[i][j] += coeff * M[i][j]

    PD_raw = {}
    add_poly(PD_raw, 2, TT, F(1))
    for k, c in ((2, 2), (4, -9)):
        add_poly(PD_raw, k, TX, F(c))
    for k, c in ((2, 4), (4, -36), (6, 81)):
        add_poly(PD_raw, k, XX, F(c))
    for k, c in ((0, 1), (2, -19), (4, 99), (6, -81)):
        add_poly(PD_raw, k, Y2, F(c, 6))
    for k, c in ((2, 1), (4, -1)):
        add_poly(PD_raw, k, TQ, F(-9, 6) * c)
    for k, c in ((2, 2), (4, -11), (6, 9)):
        add_poly(PD_raw, k, XQ, F(-9, 6) * c)
    for k, c in ((2, 1), (4, -2), (6, 1)):
        add_poly(PD_raw, k, Q2, F(81, 48) * c)
    PD = {
        k: [[F(49, 9) * (M[i][j] + M[j][i]) / 2 for j in range(35)] for i in range(35)]
        for k, M in PD_raw.items()
    }

    PM_raw = {}
    add_poly(PM_raw, 6, XX, F(1))
    for k, c in ((4, 1), (6, -1)):
        add_poly(PM_raw, k, Y2, F(c, 6))
    for k, c in ((4, 1), (6, -1)):
        add_poly(PM_raw, k, XQ, F(c, 6))
    for k, c in ((2, 1), (4, -2), (6, 1)):
        add_poly(PM_raw, k, Q2, F(c, 48))
    PM = {
        k: [[F(49, 9) * (M[i][j] + M[j][i]) / 2 for j in range(35)] for i in range(35)]
        for k, M in PM_raw.items()
    }

    def u_integ(k, a_u, b_u):
        def prim(x):
            return x ** (k + 1) / (k + 1) - 2 * (x ** (k + 3)) / (k + 3) + (x ** (k + 5)) / (k + 5)
        return F(15, 8) * (prim(b_u) - prim(a_u))

    Bm = [[sum(u_integ(k, F(0), F(1)) * PD[k][i][j] for k in PD) for j in range(35)] for i in range(35)]
    X_de = [[(F(9800, 99) if i == j else F(0)) - Bm[i][j] for j in range(35)] for i in range(35)]
    require(psd_ldlt_exact(X_de, strict=False), "9800/99 I - mean_{S^6} D_e^2 PSD")

    NP = 128
    edges = [F(k, NP) for k in range(NP + 1)]
    mass = [u_integ(0, a_u, b_u) for a_u, b_u in zip(edges, edges[1:])]
    S = 10**20

    def to_scaled_int(q):
        return (q.numerator * S) // q.denominator

    blks = [[0, 9, 14, 20, 23, 27, 28], [1, 6, 17, 31], [21, 22, 26, 29]]
    mass_i = [to_scaled_int(m) for m in mass]

    def build_blk_panels(D_poly, blk):
        panels = []
        for a_u, b_u in zip(edges, edges[1:]):
            ints = {k: u_integ(k, a_u, b_u) for k in D_poly}
            M = [[to_scaled_int(sum(ints[k] * D_poly[k][i][j] for k in D_poly)) for j in blk] for i in blk]
            panels.append(M)
        return panels

    GDs = [build_blk_panels(PD, b) for b in blks]
    GMs = [build_blk_panels(PM, b) for b in blks]

    v_int = [
        max(S // 10**8, isqrt(max(1, ((sum(GDs[0][p][i][i] for i in range(7)) // 7) * S) // max(1, mass_i[p]) * S)))
        for p in range(NP)
    ]
    w_int = [
        max(S // 10**8, isqrt(max(1, ((sum(GMs[0][p][i][i] for i in range(7)) // 7) * S) // max(1, mass_i[p]) * S)))
        for p in range(NP)
    ]

    for itn in range(900):
        cands = []
        for bi, b in enumerate(blks):
            d = len(b)
            Mb = [
                [
                    sum((GDs[bi][p][i][j] * S) // (2 * v_int[p]) + (GMs[bi][p][i][j] * S) // (2 * w_int[p]) for p in range(NP))
                    for j in range(d)
                ]
                for i in range(d)
            ]
            ls, vs = jacobi_sym_int(Mb, S, sweeps=7)
            for lv, uv in zip(ls, vs):
                cands.append((lv, bi, uv))
        lmax = max(c[0] for c in cands)
        tol = S // 500000
        top_cands = [(bi, uv) for (lv, bi, uv) in cands if lmax - lv <= tol]
        m_tot = len(top_cands)
        st_n = 5000 if itn <= 5 else max(25, 20000 // (itn + 3))
        for p in range(NP):
            sD = 0
            sM = 0
            for bi, uv in top_cands:
                d = len(blks[bi])
                qD = sum(uv[i] * GDs[bi][p][i][j] * uv[j] for i in range(d) for j in range(d)) // (S * S)
                qM = sum(uv[i] * GMs[bi][p][i][j] * uv[j] for i in range(d) for j in range(d)) // (S * S)
                sD += qD
                sM += qM
            sD = max(1, sD // m_tot)
            sM = max(1, sM // m_tot)
            nv = max(S // 10**7, isqrt((sD * S * S) // mass_i[p]))
            nw = max(S // 10**7, isqrt((sM * S * S) // mass_i[p]))
            v_int[p] = ((10000 - st_n) * v_int[p] + st_n * nv) // 10000
            w_int[p] = ((10000 - st_n) * w_int[p] + st_n * nw) // 10000

    vq = [F(x, S) for x in v_int]
    wq = [F(x, S) for x in w_int]
    require(all(x > 0 for x in vq) and all(x > 0 for x in wq), "strictly positive AM-GM panel weights")
    const_q = sum(mass[p] * (vq[p] + wq[p]) for p in range(NP)) / 2
    cD = {k: sum(u_integ(k, edges[p], edges[p + 1]) / (2 * vq[p]) for p in range(NP)) for k in PD}
    cM = {k: sum(u_integ(k, edges[p], edges[p + 1]) / (2 * wq[p]) for p in range(NP)) for k in PM}
    M_exact = [
        [sum(cD[k] * PD[k][i][j] for k in PD) + sum(cM[k] * PM[k][i][j] for k in PM) for j in range(35)]
        for i in range(35)
    ]

    grid_g = 10**24
    R_floor = [[F((M_exact[i][j] * grid_g).__floor__(), grid_g) for j in range(35)] for i in range(35)]
    R_sym = [[R_floor[min(i, j)][max(i, j)] for j in range(35)] for i in range(35)]
    gersh_allow = F(70, grid_g)
    g_flat_cap = F(1043397, 100000)
    lam_cap = g_flat_cap - const_q - gersh_allow
    require(lam_cap > 0, "positive lambda target for G_flat")
    shifted_35 = [[(lam_cap if i == j else F(0)) - R_sym[i][j] for j in range(35)] for i in range(35)]
    require(psd_ldlt_exact(shifted_35, strict=True), "exact 35x35 LDL^T certifies B + F < 1043397/100000")
    return g_flat_cap


def load_phase1_exterior_caps(jets_path):
    tau2_ext = None
    rm_ext = None
    with open(jets_path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) == 2:
                if parts[0] == "TAU2_EXT_ALL":
                    tau2_ext = F(parts[1])
                elif parts[0] == "RM_EXT_ALL":
                    rm_ext = F(parts[1])
    require(tau2_ext is not None and rm_ext is not None, "read TAU2_EXT_ALL and RM_EXT_ALL from step02_jets_a300.dat")
    return rm_ext, tau2_ext


def certify_local_driven_ball_a300(rm_ext, tau2_ext, g_flat_cap, k_total_q):
    a_scale = F(1, 300)
    s_chord = F(1, 12000)
    tau_cap = rat_sqrt_bound(tau2_ext, upper=True)
    # Core sectional/curvature operator cap C0 = 4 / a^2 = 360000 (scale-invariant C0 * s^2 = 1/400 at s/a = 1/40)
    C0_core = F(4, 1) / (a_scale * a_scale)
    require(C0_core == F(360000) and C0_core * s_chord * s_chord == F(1, 400), "exact C0_core = 360000")
    # Crossing-ball curvature guard: a ball meeting R = 0.05 of radius <= 2.5 s reaches down to guard = 0.05 - 5.005 s
    guard = F(1, 20) - F(5005, 1000) * s_chord
    m_rm = max(rm_ext, rat_sqrt_bound(F(384), upper=True) * (a_scale ** 4) / (guard ** 6))
    require(m_rm / 2 <= F(34) and m_rm <= F(67545, 1000), "crossing curvature guard Mrm <= 67.545")
    C_out = m_rm
    th = F(4, 5)
    S2_norm = F(7, 3)
    p_poinc = F(2, 7)
    qHS = rat_sqrt_bound(F(4, 3), upper=True) * tau_cap
    SX = tau_cap / rat_sqrt_bound(F(27), upper=False)
    rt7_up = rat_sqrt_bound(F(7), upper=True)
    rt3_up = rat_sqrt_bound(F(3), upper=True)
    rt3_dn = rat_sqrt_bound(F(3), upper=False)
    rtS2_up = rat_sqrt_bound(S2_norm, upper=True)
    rest_factor = rat_sqrt_bound(th ** (-7), upper=True)

    def eval_ball_err(rad_q):
        R = F(rad_q)
        slices = []
        for is_core, C_val, tau_v in ((True, C0_core, F(0)), (False, C_out, tau_cap)):
            k = C_val * R * R
            require(k < F(1, 10), "ball curvature k < 1/10")
            de = k / (6 - k)
            if is_core:
                D = (k * k) / (30 * (1 - k / 3) ** 2)
                V = F(16) * (F(1) / (a_scale * a_scale)) * R * R
            else:
                D = (1 + de) ** 6 - 1
                V = (2 * rt7_up + 2) * C_val * R * R + (tau_v * tau_v * F(4, 9)) * R * R
            Gm = max((1 + D) / (1 - de) ** 2 - 1, 1 - (1 - D) / (1 + de) ** 2)
            ga = rt7_up * ((1 + de) ** 2) * (2 * C_val + (2 * SX * SX if not is_core else F(0))) * R * R / 2
            B = rtS2_up * (1 + D) / (1 - de)
            dB1 = tau_v * R / 3
            jm = (D + de) / (1 - de)
            dB2 = jm * rtS2_up
            ex = (1 + D) * R * tau_v / rt3_dn
            inc = (rt3_up * qHS * R) if not is_core else F(0)
            slices.append({
                "g": Gm, "ga": ga, "V": V, "B": B, "b": 1 + Gm,
                "dB1": dB1, "dB2": dB2, "ex": ex, "inc": inc,
            })
        m = {key: max(sl[key] for sl in slices) for key in slices[0]}
        g = m["g"]
        ga = m["ga"]
        V = m["V"]
        B = m["B"]
        b = m["b"]
        ex = m["ex"]
        require((1 - g) * ((1 - p_poinc * ga) ** 2) - b * V * p_poinc * p_poinc > 0, "H^1_0 local ball coercivity")

        base = B + p_poinc * (ga * B + ex)
        gm = g + p_poinc * b * ga
        gu = b * (ga + p_poinc * (ga * ga + V))
        require(1 - gm - p_poinc * gu > 0, "driven staircase denominator > 0")
        m0 = base / (1 - gm - p_poinc * gu)

        er_old = F(0)
        u_lim_old = F(0)
        gr = F(0)
        for step_it in range(60):
            if step_it == 0:
                er = base + 8 * gm + 9 * gu
            else:
                max_m = max((m0 + n * rest_factor * er_old) * (th ** (2 * n)) for n in range(12))
                max_u = max((p_poinc * m0 + gr * (1 - th ** n)) * (th ** n) for n in range(40))
                er = base + max_m * gm + max_u * gu
            er = F((er * 10**28).__ceil__(), 10**28)
            er_old = er
            gr = (1 + rest_factor) * p_poinc * er / (1 - th)
            u_lim_old = p_poinc * m0 + gr

        for n in range(60):
            mn = m0 + n * rest_factor * er
            un = p_poinc * m0 + gr * (1 - th ** n)
            require(base + gm * (th ** (2 * n)) * mn + gu * (th ** n) * un <= er, "driven staircase induction")
        require(er * rest_factor * 59 * (th ** 118) < F(1, 10**8), "driven staircase geometric tail")

        K1 = rat_sqrt_bound(S2_norm * (6 * (th ** (-7) - 1) + 1 - th ** 7), upper=True) / 7
        K0 = rat_sqrt_bound(S2_norm * (th ** (-5) - 1) / 245, upper=True)

        # Exact closed-form geometric sums over n >= 0 (stronger than 400-term truncation, zero tail needed!):
        # sum_{n>=0} q^n = 1/(1-q), sum_{n>=0} n q^n = q/(1-q)^2
        def sum_const(k):
            qk = th ** k
            return F(1) / (1 - qk)

        def sum_mseq(k):
            qk = th ** k
            return m0 / (1 - qk) + rest_factor * er * qk / ((1 - qk) ** 2)

        def sum_useq(k):
            qk = th ** k
            qk1 = th ** (k + 1)
            return (p_poinc * m0 + gr) / (1 - qk) - gr / (1 - qk1)

        E1 = m["dB1"] * sum_const(1) + m["dB2"] * sum_const(2) + g * sum_mseq(2) + b * ga * sum_useq(1)
        E0 = ga * B * sum_const(2) + b * ga * sum_mseq(2) + b * ga * ga * sum_useq(3) + b * V * sum_useq(1) + ex * sum_const(1)
        tot = K1 * E1 + K0 * E0 + m["inc"] * u_lim_old
        # Check Noncore staircase local caps m_loc <= 6, g_loc = 4*rest_factor*er <= 16, u_lim <= 8*R/R = 8
        require(m0 < F(6) and 4 * rest_factor * er < F(16) and u_lim_old < F(8), "local ball caps < (6, 16, 8)")
        return tot, m0, er, u_lim_old

    e_s, m0_s, er_s, ulim_s = eval_ball_err(s_chord)
    e_15s, m0_15s, er_15s, ulim_15s = eval_ball_err(F(3, 2) * s_chord)
    require(e_s < F(26, 100) and e_15s < F(65, 100), "driven local ball e(s) < 0.26 and e(1.5s) < 0.65")

    # Round upward to clean 12-decimal rationals for downstream MPFR consumption
    def ceil_dec(q, places=12):
        sc = 10 ** places
        num = (q.numerator * sc + q.denominator - 1) // q.denominator
        out = F(num, sc)
        require(out >= q, "ceil_dec soundness")
        return out

    # Local Holder singular-integral + driven-ball point cap on B_s: (56/9) + e(s)
    h_loc_pt = ceil_dec(F(56, 9) + e_s)
    # Local Holder cap on B_{1.5 s}: (56/9)*sqrt(3/2) + e(1.5 s)
    h_loc_15s = ceil_dec(F(56, 9) * rat_sqrt_bound(F(3, 2), upper=True) + e_15s)

    # Exact global local identity I(K), Holder column H_col, and core local difference ((Phi_b - Phi_L) - E_L)
    A_cz = F(28, 9)
    B_cz = rat_sqrt_bound(F(9800, 99), upper=True)
    c_cz = A_cz * rat_sqrt_bound(F(1, 7), upper=True)
    T_cz = F(7, 3)

    def geo_ball(rad_v):
        k_c = C0_core * rad_v * rad_v
        Dc = (k_c * k_c) / (30 * (1 - k_c / 3) ** 2)
        b_j = F(1) / (1 - k_c / 6)
        k_o = F(34) * rad_v * rad_v
        Do = (1 + k_o / (6 - k_o)) ** 6 - 1
        d_m = max(Dc, Do)
        return d_m, C0_core * b_j, SX, 1 + d_m

    D_s, Cb_s, S_s, j_s = geo_ball(s_chord)
    lam_sp = F(17, 10)
    rt_lam = rat_sqrt_bound(lam_sp, upper=True)
    rt_ilam = rat_sqrt_bound(F(1) / lam_sp, upper=True)
    near_p = 2 * A_cz * (D_s / 2) * rt_lam
    far_p = s_chord * (B_cz * D_s / s_chord + j_s * (F(14, 3) + F(21, 2)) * Cb_s * s_chord + 2 * c_cz * D_s / s_chord) + j_s * 10 * S_s * s_chord * rt_ilam
    vP = near_p + far_p
    vH = 4 * A_cz * rt_lam + (2 * B_cz + c_cz) * rt_ilam
    J_P = 3 * S_s * s_chord / 7
    mean_p = j_s * (3 * S_s * s_chord / 7 + F(3, 2) * Cb_s * s_chord * s_chord * T_cz / 8 + T_cz * F(5, 16))
    dens_p = 2 * (A_cz * D_s / 2 + T_cz * D_s / 9)
    pairP = vP + J_P + mean_p + dens_p + 2 * e_s
    pairH = vH + F(1, 3)
    ptP = e_s
    ptH = F(14, 45) + 2 * A_cz
    rt7_dn = rat_sqrt_bound(F(7), upper=False)
    sing_mult = tau_cap / rt7_dn
    delta_proj = s_chord * sing_mult
    h_col = ptH + pairH
    global_base = ptP + pairP + delta_proj * h_col
    global_id = global_base + sing_mult * k_total_q

    z_rat = F(2, 3)
    x_ln = F(1, 5)
    lg_32 = 2 * (sum((x_ln ** (2 * i + 1)) / (2 * i + 1) for i in range(25)) + (x_ln ** 51) / (51 * (1 - x_ln * x_ln)))
    Fc_cz = rat_sqrt_bound(T_cz, upper=True)
    pp_core = A_cz * lg_32 + 2 * T_cz * (1 - z_rat ** 7) / 7

    def core_var_panel(hi_h, lo_h):
        L_v = s_chord * hi_h
        b_v = F(3, 2) * L_v
        D_b, Cb_b, S_b, j_b = geo_ball(b_v)
        main_t = j_b * ((1 - z_rat) * g_flat_cap + 2 * z_rat * Fc_cz)
        ann_t = L_v * j_b * ((F(14, 3) + F(21, 2)) * Cb_b * (b_v - L_v) + 10 * S_b * lg_32)
        mn_t = L_v * j_b * (6 * S_b * (1 - z_rat ** 7) / 7 + F(3, 2) * Cb_b * T_cz * (L_v * (1 - z_rat ** 7) + b_v * (1 - z_rat ** 8)) / 8)
        dn_t = (2 * D_b / hi_h) * (A_cz * (1 - z_rat * z_rat) / 2 + T_cz * ((1 - z_rat ** 7) * z_rat * z_rat + 1 - z_rat ** 9) / 9)
        cands = [main_t + ann_t + mn_t + dn_t]
        if lo_h > 0:
            cands.append(2 * pp_core / lo_h)
        return min(cands)

    core_diff_pt = pp_core + e_s
    core_diff_pr = max(core_var_panel(F(i + 1, 16), F(i, 16)) for i in range(16)) + 2 * e_s

    gb_c = ceil_dec(global_base)
    sc_c = ceil_dec(sing_mult * k_total_q, 15)
    gid_c = ceil_dec(gb_c + sc_c)
    require(global_id <= gid_c and gb_c + sc_c <= gid_c, "global_base + singlet_cost <= global_id")
    return {
        "e_s": ceil_dec(e_s),
        "e_15s": ceil_dec(e_15s),
        "m0_s": ceil_dec(m0_s),
        "er_s": ceil_dec(er_s),
        "ulim_s": ceil_dec(ulim_s),
        "h_loc_pt_s": h_loc_pt,
        "h_loc_pt_15s": h_loc_15s,
        "global_base": gb_c,
        "sing_mult": ceil_dec(sing_mult, 15),
        "singlet_cost": sc_c,
        "global_id": gid_c,
        "holder_col": ceil_dec(h_col),
        "core_diff_pt": ceil_dec(core_diff_pt),
        "core_diff_pr": ceil_dec(core_diff_pr),
    }


def load_step05_k_total(step05_dat):
    require(step05_dat.exists(), f"missing {step05_dat}")
    for line in step05_dat.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split()
        if len(parts) == 2 and parts[0] == "K_TOTAL_Q":
            return F(parts[1])
    raise RuntimeError("K_TOTAL_Q not found in step05_plain_a300.dat")


def main():
    t0_ns = time.perf_counter_ns()
    root = Path(__file__).resolve().parents[1]
    jets_path = root / "data" / "step02_jets_a300.dat"
    step05_dat = root / "data" / "step05_plain_a300.dat"
    out_json = root / "data" / "step06_exact_a300.json"

    g_flat_cap = certify_g2_cz_and_flat_pair()
    rm_ext, tau2_ext = load_phase1_exterior_caps(jets_path)
    k_total_q = load_step05_k_total(step05_dat)
    loc = certify_local_driven_ball_a300(rm_ext, tau2_ext, g_flat_cap, k_total_q)

    summary = {
        "scale": "1/300",
        "s_chord": "1/12000",
        "T0_minpoly": "T0*(T0 - I)*(T0 - 7/3 I) = 0",
        "S6_mean_S2_cap_q": "784/81",
        "S6_mean_De2_cap_q": "9800/99",
        "G_FLAT_CAP_Q": f"{g_flat_cap.numerator}/{g_flat_cap.denominator}",
        "E_LOCAL_S_Q": f"{loc['e_s'].numerator}/{loc['e_s'].denominator}",
        "E_LOCAL_15S_Q": f"{loc['e_15s'].numerator}/{loc['e_15s'].denominator}",
        "M0_LOCAL_S_Q": f"{loc['m0_s'].numerator}/{loc['m0_s'].denominator}",
        "ER_LOCAL_S_Q": f"{loc['er_s'].numerator}/{loc['er_s'].denominator}",
        "ULIM_LOCAL_S_Q": f"{loc['ulim_s'].numerator}/{loc['ulim_s'].denominator}",
        "H_LOC_PT_S_Q": f"{loc['h_loc_pt_s'].numerator}/{loc['h_loc_pt_s'].denominator}",
        "H_LOC_PT_15S_Q": f"{loc['h_loc_pt_15s'].numerator}/{loc['h_loc_pt_15s'].denominator}",
        "GLOBAL_LOCAL_BASE_Q": f"{loc['global_base'].numerator}/{loc['global_base'].denominator}",
        "SINGLET_MULT_Q": f"{loc['sing_mult'].numerator}/{loc['sing_mult'].denominator}",
        "SINGLET_COST_Q": f"{loc['singlet_cost'].numerator}/{loc['singlet_cost'].denominator}",
        "GLOBAL_LOCAL_ID_Q": f"{loc['global_id'].numerator}/{loc['global_id'].denominator}",
        "HOLDER_COLUMN_Q": f"{loc['holder_col'].numerator}/{loc['holder_col'].denominator}",
        "CORE_LOCAL_DIFF_PT_Q": f"{loc['core_diff_pt'].numerator}/{loc['core_diff_pt'].denominator}",
        "CORE_LOCAL_DIFF_PR_Q": f"{loc['core_diff_pr'].numerator}/{loc['core_diff_pr'].denominator}",
    }
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    elapsed_ms = (time.perf_counter_ns() - t0_ns) // 1000000
    print(f"[Step 06 Exact-Q a=1/300] PASS in {elapsed_ms} ms")
    print(f"  G_FLAT_CAP_Q   = {summary['G_FLAT_CAP_Q']}")
    print(f"  E_LOCAL_S_Q    = {summary['E_LOCAL_S_Q']}  E_LOCAL_15S_Q = {summary['E_LOCAL_15S_Q']}")
    print(f"  GLOBAL_ID_Q    = {summary['GLOBAL_LOCAL_ID_Q']}  HOLDER_COL_Q = {summary['HOLDER_COLUMN_Q']}")
    print(f"  CORE_DIFF_PT_Q = {summary['CORE_LOCAL_DIFF_PT_Q']}  CORE_DIFF_PR_Q = {summary['CORE_LOCAL_DIFF_PR_Q']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
