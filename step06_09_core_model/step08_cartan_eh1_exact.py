#!/usr/bin/env python3
"""Clean-room pure-Fraction Eguchi-Hanson Cartan curvature & directional SOS module (Step 8).

Proves 100% in exact rational arithmetic (zero floats, zero float(), zero bare assert,
zero third-party libraries):
  1. Exact Cartan Levi-Civita connection on scale-one Eguchi-Hanson EH_1:
     torsion-free, metric-compatible, parallel self-dual hyperkaehler triple (nabla omega_i = 0),
     Ric = 0, and Rm = +- R^-6 (8 B_1 x B_1 - 4 B_2 x B_2 - 4 B_3 x B_3).
  2. Exact covariant derivatives of curvature:
       |nabla Rm|_F^2 = 23040 F R^-14,   |nabla W|_F^2 = 5760 F R^-14,
       second Bianchi & div(Rm) = 0,
       |nabla^2 W|_F^2 = 23040 (29 z^2 - 48 z + 21) z^4   (z = R^-4),
     plus directional 3x3 principal-minor sum-of-squares bounds k1 = 48 and
     k2 knots {336, 120, 84, 96} at z in {0, 1/2, 3/4, 1}.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def require(cond, msg):
    if not cond:
        raise RuntimeError("STEP08_CARTAN_EXACT_FAILURE: " + str(msg))


class RF:
    """Exact element of Q[R, R^-1, F^(1/2), F^(-1/2)] with F = 1 - R^-4."""

    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = {}
        if d:
            for k, v in d.items():
                if v != 0:
                    self.d[k] = F(v)

    @staticmethod
    def const(c):
        return RF({(0, 0): F(c)}) if c != 0 else RF()

    @staticmethod
    def Rpow(p):
        return RF({(p, 0): F(1)})

    @staticmethod
    def Fhalf(q):
        return RF({(0, q): F(1)})

    def __add__(self, other):
        out = dict(self.d)
        for k, v in other.d.items():
            nv = out.get(k, F(0)) + v
            if nv != 0:
                out[k] = nv
            elif k in out:
                del out[k]
        return RF(out)

    def __sub__(self, other):
        out = dict(self.d)
        for k, v in other.d.items():
            nv = out.get(k, F(0)) - v
            if nv != 0:
                out[k] = nv
            elif k in out:
                del out[k]
        return RF(out)

    def __neg__(self):
        return RF({k: -v for k, v in self.d.items()})

    def __mul__(self, other):
        if isinstance(other, (int, F)):
            if other == 0:
                return RF()
            c = F(other)
            return RF({k: v * c for k, v in self.d.items()})
        out = {}
        for (p1, q1), v1 in self.d.items():
            for (p2, q2), v2 in other.d.items():
                k = (p1 + p2, q1 + q2)
                nv = out.get(k, F(0)) + v1 * v2
                if nv != 0:
                    out[k] = nv
                elif k in out:
                    del out[k]
        return RF(out)

    def __rmul__(self, other):
        return self.__mul__(other)

    def dR(self):
        out = {}
        for (p, q), v in self.d.items():
            if p != 0:
                k = (p - 1, q)
                out[k] = out.get(k, F(0)) + v * p
            if q != 0:
                k = (p - 5, q - 2)
                out[k] = out.get(k, F(0)) + v * (2 * q)
        return RF({k: v for k, v in out.items() if v != 0})

    def clear_F(self):
        if not self.d:
            return 0, {}, {}
        qmin = min(q for _, q in self.d)
        M = (-qmin + 1) // 2 if qmin < 0 else 0
        pe, po = {}, {}
        for (p, q), v in self.d.items():
            qt = q + 2 * M
            m = qt // 2
            tgt = po if (qt % 2 == 1) else pe
            for j in range(m + 1):
                c = v * comb(m, j) * ((-1) ** j)
                kp = p - 4 * j
                nv = tgt.get(kp, F(0)) + c
                if nv != 0:
                    tgt[kp] = nv
                elif kp in tgt:
                    del tgt[kp]
        return M, pe, po

    def is_zero(self):
        _, pe, po = self.clear_F()
        return (not pe) and (not po)

    def simplify_poly(self):
        M, pe, po = self.clear_F()

        def div_F(poly):
            if not poly:
                return {}
            rem = dict(poly)
            quot = {}
            while rem:
                pmax = max(rem)
                c = rem.pop(pmax)
                quot[pmax] = quot.get(pmax, F(0)) + c
                kp = pmax - 4
                nv = rem.get(kp, F(0)) + c
                if nv != 0:
                    rem[kp] = nv
                elif kp in rem:
                    del rem[kp]
                require(len(quot) <= 500, "RF expression not divisible by F")
            return quot

        for _ in range(M):
            pe = div_F(pe)
            po = div_F(po)
        return pe, po


def poly3_add(A, B, scale_b=F(1)):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, F(0)) + scale_b * v
        if nv != 0:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def poly3_mul(A, B):
    out = {}
    for (a0, a1, a2), va in A.items():
        for (b0, b1, b2), vb in B.items():
            k = (a0 + b0, a1 + b1, a2 + b2)
            nv = out.get(k, F(0)) + va * vb
            if nv != 0:
                out[k] = nv
            elif k in out:
                del out[k]
    return out


def poly3_det(M):
    n = len(M)
    if n == 1:
        return dict(M[0][0])
    if n == 2:
        return poly3_add(poly3_mul(M[0][0], M[1][1]), poly3_mul(M[0][1], M[1][0]), F(-1))
    require(n == 3, "poly3_det expects 1x1, 2x2, or 3x3")
    t0 = poly3_mul(M[0][0], poly3_det([[M[1][1], M[1][2]], [M[2][1], M[2][2]]]))
    t1 = poly3_mul(M[0][1], poly3_det([[M[1][0], M[1][2]], [M[2][0], M[2][2]]]))
    t2 = poly3_mul(M[0][2], poly3_det([[M[1][0], M[1][1]], [M[2][0], M[2][1]]]))
    return poly3_add(poly3_add(t0, t1, F(-1)), t2, F(1))


def check_principal_sos_bounds(mat3, cap_q):
    size_poly = {(2, 0, 0): F(1), (0, 2, 0): F(1), (0, 0, 2): F(1)}
    for i in range(3):
        for j in range(i + 1, 3):
            require(mat3[i][j] == mat3[j][i], "3x3 directional tensor must be symmetric")
    term_count = 0
    for sgn in (-1, 1):
        cand = [
            [
                poly3_add(
                    poly3_mul({(0, 0, 0): F(cap_q)}, size_poly) if i == j else {},
                    mat3[i][j],
                    F(sgn),
                )
                for j in range(3)
            ]
            for i in range(3)
        ]
        for deg in (1, 2, 3):
            for idx in combinations(range(3), deg):
                sub = [[cand[r][c] for c in idx] for r in idx]
                det_p = poly3_det(sub)
                for exps, coef in det_p.items():
                    require(all(e % 2 == 0 for e in exps) and coef >= 0, f"minor SOS failed: {exps}, {coef}")
                term_count += len(det_p)
    return term_count


def verify_cartan_eh1_curvature():
    ZERO = RF()
    HALF = RF.const(F(1, 2))
    F_half = RF.Fhalf(1)
    R1 = RF.Rpow(1)

    a_rad = [
        ZERO,
        (HALF * R1 * F_half).dR() * F_half * RF({(-1, -1): F(2)}),
        (HALF * R1).dR() * F_half * RF({(-1, 0): F(2)}),
        (HALF * R1).dR() * F_half * RF({(-1, 0): F(2)}),
    ]
    b_ang = [ZERO, RF({(-1, 1): F(2)}), RF({(-1, -1): F(2)}), RF({(-1, -1): F(2)})]

    C_st = [[[ZERO for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for i in (1, 2, 3):
        C_st[i][0][i] = a_rad[i]
        C_st[i][i][0] = -a_rad[i]
    for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        C_st[i][j][k] = b_ang[i]
        C_st[i][k][j] = -b_ang[i]

    Gam = [
        [[HALF * (C_st[a][b][c] - C_st[b][a][c] - C_st[c][a][b]) for b in range(4)] for a in range(4)]
        for c in range(4)
    ]
    for c, a, b in product(range(4), repeat=3):
        require((Gam[c][a][b] + Gam[c][b][a]).is_zero(), "Levi-Civita skew-symmetry")
        require((C_st[a][b][c] + Gam[b][a][c] - Gam[c][a][b]).is_zero(), "Levi-Civita torsion-free")

    Rm = [[[[ZERO for _ in range(4)] for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a, b, p, q in product(range(4), repeat=4):
        val = ZERO
        if p == 0:
            val = val + F_half * Gam[q][a][b].dR()
        if q == 0:
            val = val - F_half * Gam[p][a][b].dR()
        for r in range(4):
            if not Gam[r][a][b].is_zero() and not C_st[r][p][q].is_zero():
                val = val + Gam[r][a][b] * C_st[r][p][q]
        for d in range(4):
            if not Gam[p][a][d].is_zero() and not Gam[q][d][b].is_zero():
                val = val + Gam[p][a][d] * Gam[q][d][b]
            if not Gam[q][a][d].is_zero() and not Gam[p][d][b].is_zero():
                val = val - Gam[q][a][d] * Gam[p][d][b]
        Rm[a][b][p][q] = val

    for b, q in product(range(4), repeat=2):
        ric = sum((Rm[a][b][a][q] for a in range(4)), ZERO)
        require(ric.is_zero(), "Ricci-flatness of EH_1")

    bmat = [[[0] * 4 for _ in range(4)] for _ in range(3)]
    om_mat = [[[0] * 4 for _ in range(4)] for _ in range(3)]
    for idx, (p, q, r, s) in enumerate(((0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))):
        bmat[idx][p][q] = 1
        bmat[idx][q][p] = -1
        bmat[idx][r][s] = -1
        bmat[idx][s][r] = 1
        om_mat[idx][p][q] = 1
        om_mat[idx][q][p] = -1
        om_mat[idx][r][s] = 1
        om_mat[idx][s][r] = -1

    def cov_deriv(T, rank):
        out = {}
        for m in range(4):
            for idx in product(range(4), repeat=rank):
                val = F_half * T[idx].dR() if (m == 0 and idx in T) else ZERO
                for ax in range(rank):
                    ia = idx[ax]
                    for j in range(4):
                        g = Gam[m][j][ia]
                        if not g.is_zero():
                            idx2 = idx[:ax] + (j,) + idx[ax + 1:]
                            if idx2 in T:
                                val = val - g * T[idx2]
                if not val.is_zero():
                    out[(m,) + idx] = val
        return out

    for i in range(3):
        omT = {(a, b): RF.const(om_mat[i][a][b]) for a, b in product(range(4), repeat=2) if om_mat[i][a][b] != 0}
        require(len(cov_deriv(omT, 2)) == 0, "self-dual Kahler form parallel")

    # Standard orientation R_0101 = +4 R^-6 (matching Weitzenbock -16 on dt_e ^ B_1)
    pe01, po01 = Rm[0][1][0][1].simplify_poly()
    require(not po01 and set(pe01) == {-6} and abs(pe01[-6]) == 4, "R_0101 = +-4 R^-6")
    sgn_std = 1 if pe01[-6] == F(4) else -1
    Rm_std = {
        (a, b, p, q): Rm[a][b][p][q] * sgn_std
        for a, b, p, q in product(range(4), repeat=4)
        if not Rm[a][b][p][q].is_zero()
    }
    for a, b, p, q in product(range(4), repeat=4):
        pred = RF({(-6, 0): F(4 * bmat[0][a][b] * bmat[0][p][q] - 2 * bmat[1][a][b] * bmat[1][p][q] - 2 * bmat[2][a][b] * bmat[2][p][q])})
        require((Rm_std.get((a, b, p, q), ZERO) - pred).is_zero(), "Rm_std = R^-6 (8 B_1^2 - 4 B_2^2 - 4 B_3^2)")

    dRm = cov_deriv(Rm_std, 4)
    n2_dRm = sum((v * v for v in dRm.values()), ZERO)
    pe_d1, po_d1 = n2_dRm.simplify_poly()
    require(not po_d1 and pe_d1 == {-14: F(23040), -18: F(-23040)}, "|nabla Rm|_F^2 = 23040 F R^-14")

    for m, a, b, p, q in product(range(4), repeat=5):
        s_bi = dRm.get((m, a, b, p, q), ZERO) + dRm.get((p, a, b, q, m), ZERO) + dRm.get((q, a, b, m, p), ZERO)
        require(s_bi.is_zero(), "second Bianchi identity")
    for a, b, q in product(range(4), repeat=3):
        s_div = sum((dRm.get((p, a, b, p, q), ZERO) for p in range(4)), ZERO)
        require(s_div.is_zero(), "div(Rm) = 0")

    dRm_int = {}
    for k, v in dRm.items():
        pe, po = (v * RF({(7, -1): F(1)})).simplify_poly()
        require(not po and set(pe) <= {0}, "dRm / (sqrt(F) R^-7) constant")
        c = pe.get(0, F(0))
        require(c.denominator == 1, "integer dRm coefficient")
        dRm_int[k] = int(c)
    require(sum(v * v for v in dRm_int.values()) == 23040, "sum(dRm_int^2) = 23040")

    A2 = [[[ZERO for _ in range(3)] for _ in range(3)] for _ in range(4)]
    for m in range(4):
        for i in range(3):
            nb = [[ZERO] * 4 for _ in range(4)]
            for a, b in product(range(4), repeat=2):
                s_val = ZERO
                for c in range(4):
                    if bmat[i][c][b] != 0:
                        s_val = s_val - Gam[m][c][a] * bmat[i][c][b]
                    if bmat[i][a][c] != 0:
                        s_val = s_val - Gam[m][c][b] * bmat[i][a][c]
                nb[a][b] = s_val
            for j in range(3):
                ip_val = sum((nb[a][b] * bmat[j][a][b] for a, b in product(range(4), repeat=2) if bmat[j][a][b] != 0), ZERO)
                A2[m][j][i] = ip_val * F(1, 4)

    W_mat = {(0, 0): RF({(-6, 0): F(8)}), (1, 1): RF({(-6, 0): F(-4)}), (2, 2): RF({(-6, 0): F(-4)})}
    dW = {}
    for m, i, j in product(range(4), range(3), range(3)):
        v = F_half * W_mat[(i, j)].dR() if (m == 0 and (i, j) in W_mat) else ZERO
        for k in range(3):
            if (k, j) in W_mat and not A2[m][k][i].is_zero():
                v = v - A2[m][k][i] * W_mat[(k, j)]
            if (i, k) in W_mat and not A2[m][k][j].is_zero():
                v = v - A2[m][k][j] * W_mat[(i, k)]
        if not v.is_zero():
            dW[(m, i, j)] = v

    d2W = {}
    for n, m, i, j in product(range(4), range(4), range(3), range(3)):
        v = F_half * dW[(m, i, j)].dR() if (n == 0 and (m, i, j) in dW) else ZERO
        for r in range(4):
            if (r, i, j) in dW and not Gam[n][r][m].is_zero():
                v = v - Gam[n][r][m] * dW[(r, i, j)]
        for k in range(3):
            if (m, k, j) in dW and not A2[n][k][i].is_zero():
                v = v - A2[n][k][i] * dW[(m, k, j)]
            if (m, i, k) in dW and not A2[n][k][j].is_zero():
                v = v - A2[n][k][j] * dW[(m, i, k)]
        if not v.is_zero():
            d2W[(n, m, i, j)] = v

    pe_w2, po_w2 = sum((v * v for v in d2W.values()), ZERO).simplify_poly()
    require(
        not po_w2 and pe_w2 == {-16: F(23040 * 21), -20: F(-23040 * 48), -24: F(23040 * 29)},
        "|nabla^2 W|_F^2 = 23040 (29 z^2 - 48 z + 21) z^4",
    )

    # Pure-Fraction directional principal-minor SOS proofs (slice v_3 = 0 by SO(2) axial symmetry around e^1):
    def scaled_z(rf_val, pair, z_val):
        ev, od = (rf_val * RF({pair: F(1)})).simplify_poly()
        require(not od and set(ev) <= {0, -4}, "expected radial degree 0 and -4")
        return ev.get(0, F(0)) + F(z_val) * ev.get(-4, F(0))

    v_mon = [{(1, 0, 0): F(1)}, {(0, 1, 0): F(1)}, {(0, 0, 1): F(1)}]
    g1_mat = [[{} for _ in range(3)] for _ in range(3)]
    for i, j in product(range(3), repeat=2):
        acc = {}
        for n in range(3):
            c = scaled_z(dW.get((n, i, j), ZERO), (7, -1), F(0))
            if c != 0:
                acc = poly3_add(acc, v_mon[n], c)
        g1_mat[i][j] = acc
    g1_sq = [
        [
            poly3_add(
                poly3_add(poly3_mul(g1_mat[i][0], g1_mat[0][j]), poly3_mul(g1_mat[i][1], g1_mat[1][j])),
                poly3_mul(g1_mat[i][2], g1_mat[2][j]),
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    check_principal_sos_bounds(g1_sq, F(48 * 48))

    knots = (F(0), F(1, 2), F(3, 4), F(1))
    knot_caps = (F(336), F(120), F(84), F(96))
    for z_k, cap_k in zip(knots, knot_caps):
        g2_mat = [[{} for _ in range(3)] for _ in range(3)]
        for i, j in product(range(3), repeat=2):
            acc = {}
            for n, m in product(range(3), repeat=2):
                sym_rf = (d2W.get((n, m, i, j), ZERO) + d2W.get((m, n, i, j), ZERO)) * F(1, 2)
                c = scaled_z(sym_rf, (8, 0), z_k)
                if c != 0:
                    acc = poly3_add(acc, poly3_mul(v_mon[n], v_mon[m]), c)
            g2_mat[i][j] = acc
        check_principal_sos_bounds(g2_mat, cap_k)

    for l_z, r_z, vl, vr in zip(knots, knots[1:], knot_caps, knot_caps[1:]):
        slope = (vr - vl) / (r_z - l_z)
        icept = vl - slope * l_z
        require(min(2 * icept + 3 * slope * l_z, 2 * icept + 3 * slope * r_z) > 0, "monotone radial k2 envelope")

    Rm1_int = {
        (a, b, p, q): int(v.simplify_poly()[0].get(-6, F(0)))
        for (a, b, p, q), v in Rm_std.items()
    }
    return Rm1_int, dRm_int
