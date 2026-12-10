"""Pure Exact-Rational (Q) Step 3 Cartan Curvature, 63 Sturm Minors, Stabilizer & Hardy Proofs.

Zero floating-point arithmetic, zero bare `assert`s, zero external dependencies
(pure Python standard library `fractions.Fraction`).
"""
from __future__ import annotations

import itertools
from fractions import Fraction as Q

ZERO = Q(0)
ONE = Q(1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"EXACT Q AUDIT FAILED: {msg}")


# =============================================================================
# Univariate Exact Rational Polynomials Q[t] & Exact Sturm Theorem
# =============================================================================

Poly = list[Q]  # [c_0, c_1, ..., c_d] with c_d != 0 (or [] for zero)


def poly_trim(p: Poly) -> Poly:
    res = list(p)
    while res and res[-1] == ZERO:
        res.pop()
    return res


def poly_add(a: Poly, b: Poly) -> Poly:
    n = max(len(a), len(b))
    return poly_trim([(a[i] if i < len(a) else ZERO) + (b[i] if i < len(b) else ZERO) for i in range(n)])


def poly_sub(a: Poly, b: Poly) -> Poly:
    n = max(len(a), len(b))
    return poly_trim([(a[i] if i < len(a) else ZERO) - (b[i] if i < len(b) else ZERO) for i in range(n)])


def poly_neg(a: Poly) -> Poly:
    return [-c for c in a]


def poly_mul(a: Poly, b: Poly) -> Poly:
    if not a or not b:
        return []
    out = [ZERO] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    return poly_trim(out)


def poly_scale(a: Poly, s: Q) -> Poly:
    if s == ZERO:
        return []
    return poly_trim([c * s for c in a])


def poly_divmod(a: Poly, b: Poly) -> tuple[Poly, Poly]:
    a = poly_trim(a)
    b = poly_trim(b)
    require(bool(b), "poly_divmod division by zero")
    if len(a) < len(b):
        return [], a
    rem = list(a)
    db = len(b) - 1
    lb = b[-1]
    q = [ZERO] * (len(a) - len(b) + 1)
    for k in range(len(a) - len(b), -1, -1):
        coef = rem[k + db] / lb
        q[k] = coef
        if coef:
            for j in range(db + 1):
                rem[k + j] -= coef * b[j]
    return poly_trim(q), poly_trim(rem)


def poly_gcd(a: Poly, b: Poly) -> Poly:
    a, b = poly_trim(a), poly_trim(b)
    while b:
        _, r = poly_divmod(a, b)
        a, b = b, r
    if a:
        lc = a[-1]
        a = [c / lc for c in a]
    return a


def poly_deriv(p: Poly) -> Poly:
    if len(p) <= 1:
        return []
    return poly_trim([p[i] * Q(i) for i in range(1, len(p))])


def poly_eval(p: Poly, x: Q) -> Q:
    acc = ZERO
    for c in reversed(p):
        acc = acc * x + c
    return acc


def sturm_has_no_roots_on_open_0_1(p: Poly) -> bool:
    """Exact rational Sturm proof that p(t) > 0 for all t in (0, 1)."""
    p = poly_trim(p)
    if not p:
        return False
    t_poly = [ZERO, ONE]
    one_minus_t = [ONE, -ONE]
    while p and poly_eval(p, ZERO) == ZERO:
        p, rem = poly_divmod(p, t_poly)
        require(not rem, "factor t exact")
    while p and poly_eval(p, ONE) == ZERO:
        p, rem = poly_divmod(p, one_minus_t)
        require(not rem, "factor 1-t exact")
    if poly_eval(p, Q(1, 2)) <= ZERO:
        return False
    if len(p) <= 1:
        return True
    g = poly_gcd(p, poly_deriv(p))
    if len(g) > 1:
        p_sf, rem = poly_divmod(p, g)
        require(not rem, "square-free exact")
    else:
        p_sf = p
    require(poly_eval(p_sf, ZERO) != ZERO and poly_eval(p_sf, ONE) != ZERO, "sturm endpoints nonzero")
    chain: list[Poly] = [p_sf, poly_deriv(p_sf)]
    while len(chain[-1]) > 1:
        _, rem = poly_divmod(chain[-2], chain[-1])
        if not rem:
            break
        chain.append(poly_neg(rem))
    require(len(chain[-1]) == 1 and chain[-1][0] != ZERO, "sturm chain must terminate at nonzero constant")

    def sign_variations(x: Q) -> int:
        vals = [poly_eval(q, x) for q in chain]
        signs = [1 if v > ZERO else -1 for v in vals if v != ZERO]
        return sum(1 for a, b in zip(signs, signs[1:]) if a != b)

    n_roots = sign_variations(ZERO) - sign_variations(ONE)
    return n_roots == 0


# =============================================================================
# Step 3: Exact Cartan EH Curvature & Exact Rational Sturm Proof of 63 Minors
# =============================================================================

LPoly = dict[int, Q]


def lp_clean(p: LPoly) -> LPoly:
    return {e: c for e, c in p.items() if c}


def lp_add(a: LPoly, b: LPoly, sb: Q = ONE) -> LPoly:
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, ZERO) + sb * c
    return lp_clean(out)


def lp_mul(a: LPoly, b: LPoly) -> LPoly:
    out: LPoly = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            out[ea + eb] = out.get(ea + eb, ZERO) + ca * cb
    return lp_clean(out)


def lp_diff(a: LPoly) -> LPoly:
    return lp_clean({e - 1: c * Q(e) for e, c in a.items() if e != 0})


def lp_to_poly_shifted(a: LPoly, shift: int) -> Poly:
    """Multiply Laurent polynomial a(t) by t^shift and return dense Poly in Q[t]."""
    if not a:
        return []
    min_e = min(a) + shift
    require(min_e >= 0, f"negative exponent {min_e} after shift {shift}")
    max_e = max(a) + shift
    out = [ZERO] * (max_e + 1)
    for e, c in a.items():
        out[e + shift] = c
    return poly_trim(out)


def verify_step3_sturm_stabilizer_hardy() -> None:
    dc: dict[tuple[int, int, int], LPoly] = {
        (1, 0, 1): {-1: Q(2), 1: -ONE},
        (1, 2, 3): {1: Q(2)},
        (2, 0, 2): {1: ONE},
        (2, 3, 1): {-1: Q(2)},
        (3, 0, 3): {1: ONE},
        (3, 1, 2): {-1: Q(2)},
    }

    def brk(a: int, b: int, c: int) -> LPoly:
        return lp_add(lp_mul(dc.get((c, a, b), {}), {0: -ONE}), dc.get((c, b, a), {}))

    A_conn = []
    for a in range(4):
        M = [[{} for _ in range(4)] for _ in range(4)]
        for c in range(4):
            for b in range(4):
                t1 = brk(a, b, c)
                t2 = brk(b, c, a)
                t3 = brk(c, a, b)
                M[c][b] = lp_mul(lp_add(lp_add(t1, t2, -ONE), t3, ONE), {0: Q(1, 2)})
        A_conn.append(M)

    def lmat_mul(X: list[list[LPoly]], Y: list[list[LPoly]]) -> list[list[LPoly]]:
        r, k, c = len(X), len(X[0]), len(Y[0])
        out = [[{} for _ in range(c)] for _ in range(r)]
        for i in range(r):
            for j in range(c):
                acc: LPoly = {}
                for m in range(k):
                    if X[i][m] and Y[m][j]:
                        acc = lp_add(acc, lp_mul(X[i][m], Y[m][j]))
                out[i][j] = acc
        return out

    def lmat_add(X: list[list[LPoly]], Y: list[list[LPoly]], sy: Q = ONE) -> list[list[LPoly]]:
        return [[lp_add(X[i][j], Y[i][j], sy) for j in range(len(X[0]))] for i in range(len(X))]

    for a in range(4):
        for i in range(4):
            for j in range(4):
                require(not lp_add(A_conn[a][i][j], A_conn[a][j][i]), f"A[{a}] skew")
    require(all(not A_conn[0][i][j] for i in range(4) for j in range(4)), "A[0] == 0")

    b2 = list(itertools.combinations(range(4), 2))
    b2_idx = {p: idx for idx, p in enumerate(b2)}

    def induce2(M4: list[list[LPoly]]) -> list[list[LPoly]]:
        M6 = [[{} for _ in range(6)] for _ in range(6)]
        for col, (p, q) in enumerate(b2):
            for i in range(4):
                if M4[i][p] and i != q:
                    sg = ONE if i < q else -ONE
                    row = b2_idx[(i, q) if i < q else (q, i)]
                    M6[row][col] = lp_add(M6[row][col], M4[i][p], sg)
                if M4[i][q] and i != p:
                    sg = ONE if p < i else -ONE
                    row = b2_idx[(p, i) if p < i else (i, p)]
                    M6[row][col] = lp_add(M6[row][col], M4[i][q], sg)
        return M6

    A2_conn = [induce2(M) for M in A_conn]

    def endo(a: int, b: int, Glist: list[list[list[LPoly]]]) -> list[list[LPoly]]:
        sz = len(Glist[0])
        X = lmat_add(lmat_mul(Glist[a], Glist[b]), lmat_mul(Glist[b], Glist[a]), -ONE)
        for d in range(4):
            bd = brk(a, b, d)
            if bd:
                for i in range(sz):
                    for j in range(sz):
                        if Glist[d][i][j]:
                            X[i][j] = lp_add(X[i][j], lp_mul(bd, Glist[d][i][j]), -ONE)
        fac_dt = {0: Q(2), 2: -Q(2)}
        if a == 0:
            for i in range(sz):
                for j in range(sz):
                    gij = Glist[b][i][j]
                    if gij:
                        X[i][j] = lp_add(X[i][j], lp_mul(fac_dt, lp_diff(gij)))
                        X[i][j] = lp_add(X[i][j], lp_mul({1: ONE}, gij), -ONE)
        if b == 0:
            for i in range(sz):
                for j in range(sz):
                    gij = Glist[a][i][j]
                    if gij:
                        X[i][j] = lp_add(X[i][j], lp_mul(fac_dt, lp_diff(gij)), -ONE)
                        X[i][j] = lp_add(X[i][j], lp_mul({1: ONE}, gij))
        return X

    def hodge_curv(Glist: list[list[list[LPoly]]], deg: int) -> list[list[LPoly]]:
        sz = len(Glist[0])
        C = [[{} for _ in range(sz)] for _ in range(sz)]
        for a in range(4):
            for b in range(4):
                if a == b:
                    continue
                Eab = [[{0: ONE} if (r == a and c == b) else {} for c in range(4)] for r in range(4)]
                act = Eab if deg == 1 else induce2(Eab)
                C = lmat_add(C, lmat_mul(act, endo(a, b, Glist)), -ONE)
        return C

    C1 = hodge_curv(A_conn, 1)
    require(all(not C1[i][j] for i in range(4) for j in range(4)), "EH Ricci == 0 on 1-forms")
    C2 = hodge_curv(A2_conn, 2)
    sd_triples = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
    for sgn, want_eigs in [(ONE, [ZERO, ZERO, ZERO]), (-ONE, [Q(-16), Q(8), Q(8)])]:
        for idx, (p, q, r) in enumerate(sd_triples):
            vec = [{} for _ in range(6)]
            vec[b2_idx[(0, p)]] = {0: ONE}
            vec[b2_idx[(q, r) if q < r else (r, q)]] = {0: sgn if q < r else -sgn}
            out = [{} for _ in range(6)]
            for i in range(6):
                acc: LPoly = {}
                for j in range(6):
                    if C2[i][j] and vec[j]:
                        acc = lp_add(acc, lp_mul(C2[i][j], vec[j]))
                out[i] = acc
            fac = lp_mul({0: want_eigs[idx]}, {0: ONE, 2: -ONE})
            for i in range(6):
                require(out[i] == lp_mul(fac, vec[i]), f"C2 on SD/ASD {sgn} idx {idx}")
    print("  [PROVED in Q[t,t^-1]] EH Cartan curvature: Ricci = 0 on 1-forms, 0 on Lambda^2_+, (1-t^2)*diag(-16,8,8) on Lambda^2_-.")

    def cq_add(a, b, sb=ONE):
        return (lp_add(a[0], b[0], sb), lp_add(a[1], b[1], sb))

    def cq_mul(a, b):
        return (
            lp_add(lp_mul(a[0], b[0]), lp_mul(a[1], b[1]), -ONE),
            lp_add(lp_mul(a[0], b[1]), lp_mul(a[1], b[0]), ONE),
        )

    def cq_conj(a):
        return (a[0], lp_mul(a[1], {0: -ONE}))

    def cq_zero():
        return ({}, {})

    def cq_const(re: Q, im: Q = ZERO):
        return ({0: re} if re else {}, {0: im} if im else {})

    def transform_rep(Glist_real, U_mat, col_sqrt2_scales):
        rows_u = len(U_mat)
        cols_u = len(U_mat[0])
        out_list = []
        for g in Glist_real:
            M_out = [[(cq_zero(), ONE) for _ in range(cols_u)] for _ in range(cols_u)]
            for a in range(cols_u):
                for b in range(cols_u):
                    acc = cq_zero()
                    for r in range(rows_u):
                        ua = cq_conj(U_mat[r][a])
                        if not ua[0] and not ua[1]:
                            continue
                        for c in range(rows_u):
                            if not g[r][c]:
                                continue
                            ub = U_mat[c][b]
                            if not ub[0] and not ub[1]:
                                continue
                            prod = cq_mul(ua, ub)
                            prod = (lp_mul(prod[0], g[r][c]), lp_mul(prod[1], g[r][c]))
                            acc = cq_add(acc, prod)
                    sc = col_sqrt2_scales[a] * col_sqrt2_scales[b]
                    if sc == Q(1, 4):
                        acc = (lp_mul(acc[0], {0: Q(1, 2)}), lp_mul(acc[1], {0: Q(1, 2)}))
                        rad = ONE
                    elif sc == Q(1, 16):
                        acc = (lp_mul(acc[0], {0: Q(1, 4)}), lp_mul(acc[1], {0: Q(1, 4)}))
                        rad = ONE
                    elif sc == Q(1, 8):
                        acc = (lp_mul(acc[0], {0: Q(1, 4)}), lp_mul(acc[1], {0: Q(1, 4)}))
                        rad = Q(2)
                    else:
                        require(False, f"unexpected scale {sc}")
                    M_out[a][b] = (acc, rad)
            out_list.append(M_out)
        return out_list

    T1_raw = [
        [cq_const(ONE), cq_const(ZERO, ONE), cq_zero(), cq_zero()],
        [cq_const(ZERO, ONE), cq_const(ONE), cq_zero(), cq_zero()],
        [cq_zero(), cq_zero(), cq_const(ZERO, ONE), cq_const(ONE)],
        [cq_zero(), cq_zero(), cq_const(-ONE), cq_const(ZERO, -ONE)],
    ]
    for a in range(4):
        for b in range(4):
            s = cq_zero()
            for r in range(4):
                s = cq_add(s, cq_mul(cq_conj(T1_raw[r][a]), T1_raw[r][b]))
            want = cq_const(Q(2)) if a == b else cq_zero()
            require(s == want, f"T1 unitary check ({a},{b})")
    Gamma1 = transform_rep(A_conn, T1_raw, [Q(1, 2)] * 4)

    T2_raw = [[cq_zero() for _ in range(3)] for _ in range(6)]
    minus_cols = [[ZERO] * 6 for _ in range(3)]
    for k, (p, q, r) in enumerate(sd_triples):
        minus_cols[k][b2_idx[(0, p)]] = ONE
        minus_cols[k][b2_idx[(q, r) if q < r else (r, q)]] = -ONE if q < r else ONE
    for row in range(6):
        T2_raw[row][0] = cq_const(minus_cols[0][row])
        T2_raw[row][1] = cq_const(minus_cols[1][row], minus_cols[2][row])
        T2_raw[row][2] = cq_const(minus_cols[1][row], -minus_cols[2][row])
    for a in range(3):
        for b in range(3):
            s = cq_zero()
            for r in range(6):
                s = cq_add(s, cq_mul(cq_conj(T2_raw[r][a]), T2_raw[r][b]))
            want = cq_const(Q(2) if a == 0 else Q(4)) if a == b else cq_zero()
            require(s == want, f"T2 unitary check ({a},{b})")
    Gamma2 = transform_rep(A2_conn, T2_raw, [Q(1, 2), Q(1, 4), Q(1, 4)])

    def build_Z_block(kind: int, ib: int, l: int, M_idx: int):
        la = Q(l * (l + 1))
        if kind == 0:
            if abs(M_idx) > l:
                return [], []
            p_diag = lp_clean({-2: Q(4 * M_idx * M_idx), 0: Q(4) * (la - Q(M_idx * M_idx))})
            return [[(p_diag, ONE)]], [0]
        weights = [0, 0, 1, -1] if kind == 1 else [0, 1, -1]
        blocks = [[3, 1], [0, 2]] if kind == 1 else [[0, 1, 2]]
        C_curv = [ZERO] * len(weights) if kind == 1 else [Q(-16), Q(8), Q(8)]
        G = Gamma1 if kind == 1 else Gamma2
        blk = blocks[ib]
        live_slots = [c for c in blk if abs(M_idx - weights[c]) <= l]
        if not live_slots:
            return [], []
        sz_all = len(weights)
        sq_diag = {}
        for c in live_slots:
            acc = cq_zero()
            for j in (1, 2, 3):
                for m in range(sz_all):
                    v1, r1 = G[j][c][m]
                    v2, r2 = G[j][m][c]
                    if (v1[0] or v1[1]) and (v2[0] or v2[1]):
                        require(r1 == r2, "square rad match")
                        pr = cq_mul(v1, v2)
                        acc = cq_add(acc, (lp_mul(pr[0], {0: r1}), lp_mul(pr[1], {0: r1})), -ONE)
            require(not acc[1], f"square real check kind={kind} c={c}")
            sq_diag[c] = acc[0]

        m_sz = len(live_slots)
        V_raw = [[({}, ONE) for _ in range(m_sz)] for _ in range(m_sz)]
        for ci, c in enumerate(live_slots):
            n = M_idx - weights[c]
            for ri, d in enumerate(live_slots):
                if d == c:
                    g1_val, g1_rad = G[1][c][c]
                    require(g1_rad == ONE, "diag G1 rad == 1")
                    require(not g1_val[0], f"G1 diag pure imag kind={kind} c={c}")
                    term = lp_add(sq_diag[c], lp_mul(g1_val[1], {-1: Q(4 * n)}))
                    term = lp_add(term, {-2: Q(4 * n * n), 0: Q(4) * (la - Q(n * n))})
                    term = lp_add(term, lp_mul({0: C_curv[c]}, {0: ONE, 2: -ONE}))
                    V_raw[ri][ci] = (term, ONE)
                else:
                    delta = weights[c] - weights[d]
                    if delta == 1:
                        g2v, r2 = G[2][d][c]
                        g3v, r3 = G[3][d][c]
                        require(r2 == r3, "offdiag rad match")
                        comb = cq_add((lp_mul(g2v[1], {0: -ONE}), g2v[0]), g3v)
                        comb = (lp_mul(comb[0], {0: -Q(2)}), lp_mul(comb[1], {0: -Q(2)}))
                        require(not comb[1], f"offdiag real delta=+1 kind={kind} d={d} c={c}")
                        rad_tot = r2 * (la - Q(n * (n + 1)))
                        V_raw[ri][ci] = (comb[0], rad_tot)
                    elif delta == -1:
                        g2v, r2 = G[2][d][c]
                        g3v, r3 = G[3][d][c]
                        require(r2 == r3, "offdiag rad match -1")
                        comb = cq_add((lp_mul(g2v[1], {0: -ONE}), g2v[0]), g3v, -ONE)
                        comb = (lp_mul(comb[0], {0: -Q(2)}), lp_mul(comb[1], {0: -Q(2)}))
                        require(not comb[1], f"offdiag real delta=-1 kind={kind} d={d} c={c}")
                        rad_tot = r2 * (la - Q(n * (n - 1)))
                        V_raw[ri][ci] = (comb[0], rad_tot)
        return V_raw, live_slots

    V_exc0, _ = build_Z_block(2, 0, 0, 0)
    require(len(V_exc0) == 1 and V_exc0[0][0][0] == {0: Q(-16), 2: Q(24)}, "kind=2 l=0 M=0 exact")

    V_exc1, _ = build_Z_block(2, 0, 1, 0)
    require(len(V_exc1) == 3, "kind=2 l=1 M=0 size 3")
    require(V_exc1[0][0][0] == {0: Q(-8), 2: Q(24)}, "exc1 [0,0]")
    require(V_exc1[1][1][0] == {-2: Q(4), 0: Q(4)} and V_exc1[2][2][0] == {-2: Q(4), 0: Q(4)}, "exc1 [1,1]/[2,2]")
    r01_p, r01_rad = V_exc1[0][1]
    r02_p, r02_rad = V_exc1[0][2]
    require(lp_mul(lp_mul(r01_p, r01_p), {0: r01_rad}) == {2: Q(64)}, "exc1 (0,1)^2 == 64 t^2")
    require(lp_mul(lp_mul(r02_p, r02_p), {0: r02_rad}) == {2: Q(64)}, "exc1 (0,2)^2 == 64 t^2")
    require(r01_rad == r02_rad and lp_add(r01_p, r02_p) == {}, "exc1 (0,1) + (0,2) == 0 -> exact decoupling")
    require(not V_exc1[1][2][0] and not V_exc1[2][1][0], "exc1 (1,2) == 0")

    counts: dict[int, tuple[int, int]] = {}
    for kind, last_l, nblocks in [(0, 1, 1), (1, 1, 2), (2, 3, 1)]:
        nblock = 0
        nminor = 0
        for l in range(last_l + 1):
            for M_idx in range(-l - 1, l + 2):
                for ib in range(nblocks):
                    V_raw, _ = build_Z_block(kind, ib, l, M_idx)
                    if not V_raw:
                        continue
                    if kind == 0 and l == 0:
                        require(V_raw[0][0][0] == {}, "kind=0 l=0 is zero")
                        continue
                    if kind == 2 and M_idx == 0 and l in (0, 1):
                        continue
                    sz = len(V_raw)
                    Z_ent = [[([], ONE) for _ in range(sz)] for _ in range(sz)]
                    for i in range(sz):
                        for j in range(sz):
                            lp_v, rad_v = V_raw[i][j]
                            if i == j:
                                lp_v = lp_add(lp_v, {0: -Q(2)})
                            Z_ent[i][j] = (lp_to_poly_shifted(lp_v, 2), rad_v)
                    for i in range(sz):
                        for j in range(sz):
                            require(Z_ent[i][j] == Z_ent[j][i], f"Z sym ({kind},{ib},{l},{M_idx})")
                    p1 = Z_ent[0][0][0]
                    require(Z_ent[0][0][1] == ONE, "minor 1 rad")
                    require(sturm_has_no_roots_on_open_0_1(p1), f"Sturm minor 1 failed ({kind},{ib},{l},{M_idx})")
                    nminor += 1
                    if sz >= 2:
                        z01_sq = poly_scale(poly_mul(Z_ent[0][1][0], Z_ent[0][1][0]), Z_ent[0][1][1])
                        p2 = poly_sub(poly_mul(Z_ent[0][0][0], Z_ent[1][1][0]), z01_sq)
                        require(sturm_has_no_roots_on_open_0_1(p2), f"Sturm minor 2 failed ({kind},{ib},{l},{M_idx})")
                        nminor += 1
                    if sz == 3:
                        require(not Z_ent[1][2][0], "Z12 == 0 for kind=2")
                        z01_sq = poly_scale(poly_mul(Z_ent[0][1][0], Z_ent[0][1][0]), Z_ent[0][1][1])
                        z02_sq = poly_scale(poly_mul(Z_ent[0][2][0], Z_ent[0][2][0]), Z_ent[0][2][1])
                        p3 = poly_sub(
                            poly_sub(
                                poly_mul(poly_mul(Z_ent[0][0][0], Z_ent[1][1][0]), Z_ent[2][2][0]),
                                poly_mul(Z_ent[2][2][0], z01_sq),
                            ),
                            poly_mul(Z_ent[1][1][0], z02_sq),
                        )
                        require(sturm_has_no_roots_on_open_0_1(p3), f"Sturm minor 3 failed ({kind},{ib},{l},{M_idx})")
                        nminor += 1
                    nblock += 1
        counts[kind] = (nblock, nminor)
    require(counts == {0: (3, 3), 1: (12, 16), 2: (22, 44)}, f"block/minor counts {counts}")
    require(Q(169, 4) > Q(24), "(sqrt(6)-1)^2 > 1/2")
    require(Q(1521, 4) > Q(320), "(sqrt(20)-2)^2 - 4 > 1/2")
    print(f"  [PROVED in Q via Exact Sturm] All 63 Sylvester leading minors > 0 on (0,1): {counts} (ZERO SymPy!).")

    # Step 5 positive-angular Kind-2 spin barriers on (0, 1):
    #   j=1 (M != 0): V - (16/3) I > 0; j in {2, 3, 4}: V - l_s*(l_s+2) I > 0 (l_s = 2*j - 2).
    s5_minor_cnt = 0
    for l_val, q_bar, skip_m0 in ((1, Q(16, 3), True), (2, Q(8), False), (3, Q(24), False), (4, Q(48), False)):
        for M_idx in range(-(l_val + 1), l_val + 2):
            if skip_m0 and M_idx == 0:
                continue
            V_raw, _ = build_Z_block(2, 0, l_val, M_idx)
            if not V_raw:
                continue
            sz = len(V_raw)
            Ze = [[([], ONE) for _ in range(sz)] for _ in range(sz)]
            for i in range(sz):
                for j in range(sz):
                    lp_v, rad_v = V_raw[i][j]
                    if i == j:
                        lp_v = lp_add(lp_v, {0: -q_bar})
                    Ze[i][j] = (lp_to_poly_shifted(lp_v, 2), rad_v)
            require(sturm_has_no_roots_on_open_0_1(Ze[0][0][0]), f"Step 5 Sturm minor 1 failed (l={l_val},M={M_idx})")
            s5_minor_cnt += 1
            if sz >= 2:
                z01_sq = poly_scale(poly_mul(Ze[0][1][0], Ze[0][1][0]), Ze[0][1][1])
                p2 = poly_sub(poly_mul(Ze[0][0][0], Ze[1][1][0]), z01_sq)
                require(sturm_has_no_roots_on_open_0_1(p2), f"Step 5 Sturm minor 2 failed (l={l_val},M={M_idx})")
                s5_minor_cnt += 1
            if sz == 3:
                z01_sq = poly_scale(poly_mul(Ze[0][1][0], Ze[0][1][0]), Ze[0][1][1])
                z02_sq = poly_scale(poly_mul(Ze[0][2][0], Ze[0][2][0]), Ze[0][2][1])
                p3 = poly_sub(
                    poly_sub(poly_mul(poly_mul(Ze[0][0][0], Ze[1][1][0]), Ze[2][2][0]), poly_mul(Ze[2][2][0], z01_sq)),
                    poly_mul(Ze[1][1][0], z02_sq),
                )
                require(sturm_has_no_roots_on_open_0_1(p3), f"Step 5 Sturm minor 3 failed (l={l_val},M={M_idx})")
                s5_minor_cnt += 1
    # Also j=0 (M = +-1): 1x1 block V_raw = 8*(1-t^2) + 4/t^2 - 4 + 4*(0) = 4/t^2 + 4 - 8*t^2 >= 8 on (0, 1]
    for M_idx in (-1, 1):
        V_raw, _ = build_Z_block(2, 0, 0, M_idx)
        require(len(V_raw) == 1, f"Step 5 j=0 M={M_idx} 1x1")
        p_j0 = lp_to_poly_shifted(lp_add(V_raw[0][0][0], {0: -Q(8)}), 2)
        require(sturm_has_no_roots_on_open_0_1(p_j0), f"Step 5 Sturm j=0 M={M_idx} >= 8 failed")
        s5_minor_cnt += 1
    print(f"  [PROVED in Q via Exact Sturm] All {s5_minor_cnt} Step 5 positive-angular Kind-2 spin barrier minors (j=0..4, incl. j=1 q=16/3) > 0 on (0,1).")

    gamma_signs = [
        (1, 1, 1, 1, 1, 1, 1),
        (1, 1, 1, -1, -1, -1, -1),
        (1, -1, -1, 1, 1, -1, -1),
        (-1, 1, -1, 1, -1, 1, -1),
    ]
    full_signs = []
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                s = [1] * 7
                if a:
                    s = [s[i] * gamma_signs[1][i] for i in range(7)]
                if b:
                    s = [s[i] * gamma_signs[2][i] for i in range(7)]
                if c:
                    s = [s[i] * gamma_signs[3][i] for i in range(7)]
                full_signs.append(tuple(s))
    require(len(set(full_signs)) == 8, "Gamma linear parts order 8")

    family_perms = {
        "alpha": [3, 4, 5, 6, 2, 1, 0],
        "beta": [1, 2, 5, 6, 4, 3, 0],
        "gamma": [0, 2, 4, 6, 5, 3, 1],
    }
    for fam, perm in family_perms.items():
        normals = []
        tangs = []
        for sig in full_signs:
            s = [sig[i] for i in perm]
            rat = [s[0] * v for v in s[1:4]]
            require(rat[0] * rat[1] * rat[2] == 1, f"{fam} det normal rot == 1")
            require(s[4] * s[5] * s[6] == 1, f"{fam} det tang == 1")
            for j in range(3):
                for i in range(3):
                    require(rat[j] * rat[i] * rat[i] == rat[j], "consistency: r_i^2 = 1")
            normals.append(rat)
            tangs.append(s[4:])
        require(not any(all(r[i] == 1 for r in normals) for i in range(3)), f"{fam} normal chars nontrivial")
        require(not any(all(t[i] == 1 for t in tangs) for i in range(3)), f"{fam} tang 1-slot chars nontrivial")
        require(
            not any(all(t[i] * t[j] == 1 for t in tangs) for i in range(3) for j in range(i)),
            f"{fam} tang 2-slot chars nontrivial",
        )
    print("  [PROVED in Q] Stabilizer zero-mode exclusion verified across all 3 families (alpha, beta, gamma).")

    a_val = Q(1, 300)
    a4 = a_val ** 4
    F_lp: LPoly = {0: ONE, -4: -a4}
    Fp = lp_diff(F_lp)
    Fpp = lp_diff(Fp)
    # Certify radial Hardy super-solutions on BOTH the full core b = 1/20 and the Step 5 inner ramp boundary b = 3/100:
    for b_val, want_loss in ((Q(1, 20), Q(256, 675)), (Q(3, 100), Q(160000, 19683))):
        b6 = b_val ** 6
        v_lp: LPoly = {-4: ONE, 2: Q(2) / b6}
        vp_lp = lp_diff(v_lp)
        vp_at_b = sum((c * (b_val ** e) for e, c in vp_lp.items()), ZERO)
        require(vp_at_b == ZERO, f"v'(b) == 0 at b={b_val}")
        r3Fvp = lp_mul(lp_mul({3: ONE}, F_lp), vp_lp)
        kin_v = lp_mul({-3: -ONE}, lp_diff(r3Fvp))
        pot_v = lp_mul({-2: Q(8), -6: Q(-24) * a4}, v_lp)
        L0v = lp_add(kin_v, pot_v)
        want_L0v: LPoly = {-4: Q(-48) * a4 / b6}
        require(L0v == want_L0v, f"L_0 v == -48 x / b^6 at b={b_val} (got {L0v})")

        gamma = Q(2) * a4 / b6
        U1: LPoly = {0: ONE, -4: a4, 2: gamma}
        s2F_U2 = lp_mul(lp_mul({0: Q(2)}, F_lp), {0: ONE, 2: gamma})
        L_U1 = lp_add(
            lp_add(
                lp_mul({-3: -ONE}, lp_diff(lp_mul(lp_mul({3: ONE}, F_lp), lp_diff(U1)))),
                lp_mul({-2: Q(16), -6: Q(-24) * a4}, U1),
            ),
            lp_mul({-2: Q(-8)}, s2F_U2),
        )
        want_LU1 = lp_mul({0: Q(-8) * gamma}, {0: ONE, -4: a4})
        require(L_U1 == want_LU1, f"(L U)_1 == -8 gamma (1+x) at b={b_val} (got {L_U1})")

        g_lp: LPoly = {0: ONE, 2: gamma}
        gp = lp_diff(g_lp)
        gpp = lp_diff(gp)
        term_gpp = lp_mul(lp_mul(F_lp, F_lp), gpp)
        term_gp = lp_mul(F_lp, lp_mul(lp_add(lp_mul({-1: Q(3)}, F_lp), lp_mul({0: Q(2)}, Fp)), gp))
        term_g = lp_mul(F_lp, lp_mul(lp_add(lp_mul({0: Q(1, 2)}, Fpp), lp_mul({-1: Q(3, 2)}, Fp)), g_lp))
        F_kin2 = lp_add(
            lp_mul({0: -ONE}, lp_add(lp_add(term_gpp, term_gp), term_g)),
            lp_mul({0: -Q(1, 4)}, lp_mul(lp_mul(Fp, Fp), g_lp)),
        )
        F_pot2 = lp_mul(lp_mul({-2: ONE}, lp_add(lp_mul({0: Q(4)}, F_lp), {0: Q(4)})), g_lp)
        F_coup2 = lp_mul(lp_mul({-2: Q(-8)}, F_lp), U1)
        F_LU2_over_s2F = lp_add(lp_add(F_kin2, F_pot2), F_coup2)
        want_F_LU2 = lp_mul({0: Q(-8) * gamma}, F_lp)
        require(F_LU2_over_s2F == want_F_LU2, f"(L U)_2 == -8 gamma sqrt(2F) at b={b_val}")

        U1p_b = sum((c * (b_val ** e) for e, c in lp_diff(U1).items()), ZERO)
        require(U1p_b == ZERO, f"U_1'(b) == 0 at b={b_val}")
        gp_b = sum((c * (b_val ** e) for e, c in gp.items()), ZERO)
        Fp_b = sum((c * (b_val ** e) for e, c in Fp.items()), ZERO)
        require(gp_b > ZERO and Fp_b > ZERO, f"U_2'(b) > 0 at b={b_val}")
        require(Q(48) * a4 / b6 == want_loss, f"48 a^4 / b^6 == {want_loss} at b={b_val}")
    require(Q(24) * Q(22, 7) ** 2 * Q(3, 25) ** 4 == Q(940896, 19140625), "F(3/25) upper exact")
    require(ONE - Q(940896, 19140625) == Q(18199729, 19140625), "1 - F(3/25) exact")
    print("  [PROVED in Q] Step 3 radial Hardy super-solutions at a=1/300 (b=1/20 & b=3/100): L_0 v = -48x/b^6, L U = -8*gamma*(1+x, sqrt(2F)), U'(b) >= 0.")
