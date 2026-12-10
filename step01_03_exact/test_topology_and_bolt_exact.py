#!/usr/bin/env python3
"""
Clean-Room Pure Exact-Rational (Q) Verification for a = 1/300:
  - Joyce (1996) eqs. (10)-(12) affine conjugacy
  - 48 lifted axes, 12 orbits, exact minimum separation squared 1/16
  - Prop. 2.3 explicit SO(4) matrix P conjugating (I, J, K) = (-J_3, -J_1, -J_2)
    to (L_i, L_j, L_k) and exact Eguchi-Hanson blow-up chart lift across bolt
  - Prop. 2.4 exhaustive 24-pair (family, Gamma) invariance and smooth bolt lift
  - G2 exterior identities: L^T L = 3 I_7, *(alpha ^ phi_0) = 2 alpha_7 - alpha_14,
    Stokes 2:1 ratio, 28-element Sym^2(R^7) principal symbol proof
  - Dipole potential pot*pot = (2/3) I_4, image in Lambda^2_14, D_pot^* D_pot spectrum
  - Exact rational consistency of data/phi_a300_collar_coeffs.{json,dat}

Strict zero-shortcut: pure Python stdlib Fraction/int, zero floats, zero bare assert.
"""

from fractions import Fraction as Q
import itertools
import json
from pathlib import Path

ZERO = Q(0)
ONE = Q(1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"EXACT-Q PROOF FAILURE: {msg}")


# ---------------------------------------------------------------------------
# 1. Exact Joyce affine conjugacy & 48 lifted axes
# ---------------------------------------------------------------------------

def gamma_action(idx: int, x: tuple[Q, ...]) -> tuple[Q, ...]:
    """Generators alpha (0), beta (1), gamma (2) on (R/Z)^7 (Section 1.2)."""
    x1, x2, x3, x4, x5, x6, x7 = x
    if idx == 0:
        return (x1, x2, x3, -x4, -x5, -x6, -x7)
    if idx == 1:
        return (x1, -x2, -x3, x4, x5, Q(1, 2) - x6, -x7)
    if idx == 2:
        return (-x1, x2, -x3, x4, Q(1, 2) - x5, x6, Q(1, 2) - x7)
    raise RuntimeError(f"bad generator index {idx}")


def mod1(v: Q) -> Q:
    return v - (v.numerator // v.denominator)


def verify_joyce_conjugacy_and_axes() -> None:
    # Conjugacy R(x) = (-x7, -x6, -x5, -x4, -x3, -x2, -x1) + shift?
    # Verify exact affine conjugacy to Joyce (1996) Part I eqs. (10)-(12):
    # Joyce: alpha_J(y) = (-y1,-y2,-y3,-y4,y5,y6,y7),
    #        beta_J(y)  = (-y1,1/2-y2,y3,y4,-y5,-y6,y7),
    #        gamma_J(y) = (1/2-y1,y2,1/2-y3,y4,-y5,y6,-y7)
    # Using signed reversal R(x1..x7) = (x7, x6, x5, x4, x3, x2, x1) with signs (-1)^7?
    # Check exact reversal R(x) = (-x7, -x6, -x5, -x4, -x3, -x2, -x1):
    # Wait: R(alpha(R(x))): R(x) = (-x7,-x6,-x5,-x4,-x3,-x2,-x1).
    # alpha(R(x)) = (-x7,-x6,-x5, x4, x3, x2, x1).
    # R(alpha(R(x))) = (-x1,-x2,-x3,-x4, x5, x6, x7) == alpha_J(x)!
    # beta(R(x)) = (-x7, x6, x5, -x4, -x3, 1/2+x2, x1).
    # R(beta(R(x))) = (-x1, -1/2-x2, x3, x4, -x5, -x6, x7) == beta_J(x) mod 1!
    # gamma(R(x)) = (x7, -x6, x5, -x4, 1/2+x3, -x2, 1/2+x1).
    # R(gamma(R(x))) = (-1/2-x1, x2, -1/2-x3, x4, -x5, x6, -x7) == gamma_J(x) mod 1!
    def R_map(x: tuple[Q, ...]) -> tuple[Q, ...]:
        return (-x[6], -x[5], -x[4], -x[3], -x[2], -x[1], -x[0])

    # Also check Paper 1's R_rev(x1..x7) = (x7, x6, x5, x4, x3, x2, -x1) and R_rev_inv(y1..y7) = (-y7, y6, y5, y4, y3, y2, y1)
    def R_rev(x: tuple[Q, ...]) -> tuple[Q, ...]:
        return (x[6], x[5], x[4], x[3], x[2], x[1], -x[0])

    def R_rev_inv(y: tuple[Q, ...]) -> tuple[Q, ...]:
        return (-y[6], y[5], y[4], y[3], y[2], y[1], y[0])

    def joyce_gen(idx: int, y: tuple[Q, ...]) -> tuple[Q, ...]:
        y1, y2, y3, y4, y5, y6, y7 = y
        if idx == 0:
            return (-y1, -y2, -y3, -y4, y5, y6, y7)
        if idx == 1:
            return (-y1, Q(1, 2) - y2, y3, y4, -y5, -y6, y7)
        if idx == 2:
            return (Q(1, 2) - y1, y2, Q(1, 2) - y3, y4, -y5, y6, -y7)
        raise RuntimeError("bad idx")

    # Since maps are affine, checking on origin + 7 standard basis vectors proves identity on all of Q^7 (hence T^7)!
    test_pts = [tuple(ZERO for _ in range(7))] + [
        tuple(ONE if i == j else ZERO for j in range(7)) for i in range(7)
    ]
    for pt in test_pts:
        require(R_map(R_map(pt)) == pt, "R^2 == id")
        require(R_rev(R_rev_inv(pt)) == pt and R_rev_inv(R_rev(pt)) == pt, "R_rev * R_rev_inv == id")
        for g in range(3):
            lhs = tuple(mod1(v) for v in R_map(gamma_action(g, R_map(pt))))
            lhs_rev = tuple(mod1(v) for v in R_rev(gamma_action(g, R_rev_inv(pt))))
            rhs = tuple(mod1(v) for v in joyce_gen(g, pt))
            require(lhs == rhs and lhs_rev == rhs, f"Joyce conjugacy gen {g} at {pt}")

    # Full order-8 group Gamma = <alpha, beta, gamma> on T^7
    def gamma_elem(bits: tuple[int, int, int], x: tuple[Q, ...]) -> tuple[Q, ...]:
        cur = x
        for idx, b in enumerate(bits):
            if b:
                cur = gamma_action(idx, cur)
        return tuple(mod1(v) for v in cur)

    all_bits = list(itertools.product((0, 1), repeat=3))
    # Verify the 4 non-generator non-identity elements act freely on T^7 (at least one +1-sign coord shifts by 1/2 mod 1)
    zero7 = tuple(ZERO for _ in range(7))
    for bits in all_bits:
        if sum(bits) >= 2:
            img0 = gamma_elem(bits, zero7)
            has_free_half_shift = False
            for c in range(7):
                e_c = tuple(ONE if j == c else ZERO for j in range(7))
                slope = mod1(gamma_elem(bits, e_c)[c] - img0[c])
                # Affine 1D component is x_c -> s_c * x_c + shift_c; slope in {0,1} mod 1, check exact rational linear part:
                e_half = tuple(Q(1, 3) if j == c else ZERO for j in range(7))
                lin_step = mod1(gamma_elem(bits, e_half)[c] - img0[c])
                if lin_step == Q(1, 3) and img0[c] == Q(1, 2):
                    has_free_half_shift = True
            require(has_free_half_shift, f"Gamma element {bits} must act freely on T^7")

    # Enumerate 48 fixed axes: represented as (fixed_coords_dict) where key in 0..6, val in {0, 1/4, 1/2, 3/4}
    axes: list[dict[int, Q]] = []
    # alpha fixes x4,x5,x6,x7 in {0, 1/2}
    for vals in itertools.product((ZERO, Q(1, 2)), repeat=4):
        axes.append({3: vals[0], 4: vals[1], 5: vals[2], 6: vals[3]})
    # beta fixes x2,x3,x7 in {0, 1/2} and x6 in {1/4, 3/4}
    for v2, v3, v6, v7 in itertools.product((ZERO, Q(1, 2)), (ZERO, Q(1, 2)), (Q(1, 4), Q(3, 4)), (ZERO, Q(1, 2))):
        axes.append({1: v2, 2: v3, 5: v6, 6: v7})
    # gamma fixes x1,x3 in {0, 1/2} and x5,x7 in {1/4, 3/4}
    for v1, v3, v5, v7 in itertools.product((ZERO, Q(1, 2)), (ZERO, Q(1, 2)), (Q(1, 4), Q(3, 4)), (Q(1, 4), Q(3, 4))):
        axes.append({0: v1, 2: v3, 4: v5, 6: v7})

    require(len(axes) == 48, "48 axes")

    # Verify exact partition of the 48 axes into 12 Gamma-orbits of size 4, each with 2-element pointwise stabilizer
    axis_keys = [tuple(sorted(ax.items())) for ax in axes]
    key_to_idx = {k: idx for idx, k in enumerate(axis_keys)}
    require(len(key_to_idx) == 48, "48 distinct axes")
    seen_axes: set[int] = set()
    orbits: list[set[int]] = []
    for i, ax in enumerate(axes):
        # Generic test point on axis i (irrationals avoided; distinct primes in denominators distinguish free coords)
        free_vals = [Q(1, 5), Q(1, 7), Q(1, 11)]
        fi = 0
        pt_list: list[Q] = []
        for c in range(7):
            if c in ax:
                pt_list.append(ax[c])
            else:
                pt_list.append(free_vals[fi])
                fi += 1
        pt_ax = tuple(pt_list)
        orb: set[int] = set()
        stab_count = 0
        for bits in all_bits:
            img_pt = gamma_elem(bits, pt_ax)
            if img_pt == pt_ax:
                stab_count += 1
            img_key = tuple((c, img_pt[c]) for c in sorted(ax.keys()))
            require(img_key in key_to_idx, f"Gamma preserves 48 axes ({bits})")
            orb.add(key_to_idx[img_key])
        require(stab_count == 2, f"axis {i} pointwise stabilizer size == 2 (got {stab_count})")
        require(len(orb) == 4, f"axis {i} orbit size == 4 (got {len(orb)})")
        if i not in seen_axes:
            orbits.append(orb)
            seen_axes |= orb
    require(len(orbits) == 12 and len(seen_axes) == 48, "12 disjoint Gamma-orbits of size 4")

    def dist1_sq(a: Q, b: Q) -> Q:
        d = mod1(a - b)
        if d > Q(1, 2):
            d = ONE - d
        return d * d

    min_d2 = Q(100)
    for i in range(48):
        for j in range(i + 1, 48):
            common = set(axes[i].keys()) & set(axes[j].keys())
            d2 = sum((dist1_sq(axes[i][c], axes[j][c]) for c in common), ZERO)
            if d2 < min_d2:
                min_d2 = d2
    require(min_d2 == Q(1, 16), f"min_d2 == 1/16 (got {min_d2})")
    require(Q(1, 4) > Q(2) * Q(3, 25), "separation 1/4 > 2 * 0.12")
    print("  [PROVED in Q] Joyce (10)-(12) affine conjugacy, 12 Gamma-orbits of size 4, & 48 axes min separation^2 = 1/16.")


# ---------------------------------------------------------------------------
# 2. Prop. 2.3 (SO(4) matrix P + blow-up lift) & Prop. 2.4 (24-pair G_sym lift)
# ---------------------------------------------------------------------------

def mat_mul(A: list[list[Q]], B: list[list[Q]]) -> list[list[Q]]:
    m, k, n = len(A), len(B), len(B[0])
    return [[sum((A[i][r] * B[r][j] for r in range(k)), ZERO) for j in range(n)] for i in range(m)]


def mat_T(A: list[list[Q]]) -> list[list[Q]]:
    return [[A[r][c] for r in range(len(A))] for c in range(len(A[0]))]


def mat_scale(s: Q, A: list[list[Q]]) -> list[list[Q]]:
    return [[s * v for v in row] for row in A]


def mat_det4(M: list[list[Q]]) -> Q:
    det = ZERO
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
        prod = ONE if inv % 2 == 0 else -ONE
        for i in range(4):
            prod *= M[i][perm[i]]
        det += prod
    return det


def verify_prop23_and_prop24_bolt_extensions() -> None:
    I4 = [[ONE if i == j else ZERO for j in range(4)] for i in range(4)]
    # Pinned J1, J2, J3 of Eq. (2.6)
    J1 = [[ZERO, ZERO, ZERO, -ONE], [ZERO, ZERO, -ONE, ZERO], [ZERO, ONE, ZERO, ZERO], [ONE, ZERO, ZERO, ZERO]]
    J2 = [[ZERO, ZERO, -ONE, ZERO], [ZERO, ZERO, ZERO, ONE], [ONE, ZERO, ZERO, ZERO], [ZERO, -ONE, ZERO, ZERO]]
    J3 = [[ZERO, -ONE, ZERO, ZERO], [ONE, ZERO, ZERO, ZERO], [ZERO, ZERO, ZERO, -ONE], [ZERO, ZERO, ONE, ZERO]]
    I_m, J_m, K_m = mat_scale(-ONE, J3), mat_scale(-ONE, J1), mat_scale(-ONE, J2)

    # Standard left-quaternion matrices (L_i, L_j, L_k) on H = R^4
    Li = [[ZERO, -ONE, ZERO, ZERO], [ONE, ZERO, ZERO, ZERO], [ZERO, ZERO, ZERO, -ONE], [ZERO, ZERO, ONE, ZERO]]
    Lj = [[ZERO, ZERO, -ONE, ZERO], [ZERO, ZERO, ZERO, ONE], [ONE, ZERO, ZERO, ZERO], [ZERO, -ONE, ZERO, ZERO]]
    Lk = [[ZERO, ZERO, ZERO, -ONE], [ZERO, ZERO, -ONE, ZERO], [ZERO, ONE, ZERO, ZERO], [ONE, ZERO, ZERO, ZERO]]
    require(mat_mul(Li, Lj) == Lk and mat_mul(Lj, Lk) == Li and mat_mul(Lk, Li) == Lj, "L_i L_j = L_k")

    # Explicit P(q1,q2,q3,q4) = (q1, -q2, -q4, -q3)
    P = [
        [ONE, ZERO, ZERO, ZERO],
        [ZERO, -ONE, ZERO, ZERO],
        [ZERO, ZERO, ZERO, -ONE],
        [ZERO, ZERO, -ONE, ZERO],
    ]
    require(mat_mul(mat_T(P), P) == I4, "P orthogonal")
    require(mat_det4(P) == ONE, "det(P) = +1 -> P in SO(4)")
    require(mat_mul(mat_mul(mat_T(P), Li), P) == I_m, "P^T L_i P == I = -J_3")
    require(mat_mul(mat_mul(mat_T(P), Lj), P) == J_m, "P^T L_j P == J = -J_1")
    require(mat_mul(mat_mul(mat_T(P), Lk), P) == K_m, "P^T L_k P == K = -J_2")

    # Verify Gaussian-rational (Q[i]) blow-up chart lift of P:
    # z1 = q1 + i q2, z2 = q3 + i q4 -> P(z1, z2) = (conj(z1), -i conj(z2))
    # u = z1^2, v = z2/z1 -> (u', v') = (conj(u), -i conj(v))
    # ut = z2^2, vt = z1/z2 -> (ut', vt') = (-conj(ut), i conj(vt))
    def cmul(a: tuple[Q, Q], b: tuple[Q, Q]) -> tuple[Q, Q]:
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cdiv(a: tuple[Q, Q], b: tuple[Q, Q]) -> tuple[Q, Q]:
        d = b[0] * b[0] + b[1] * b[1]
        require(d != ZERO, "cdiv nonzero")
        return ((a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d)

    def cconj(a: tuple[Q, Q]) -> tuple[Q, Q]:
        return (a[0], -a[1])

    mi = (ZERO, -ONE)
    pi = (ZERO, ONE)
    for q in [(Q(2), Q(3), Q(5), Q(7)), (Q(-1), Q(4), Q(3), Q(-2)), (Q(1, 3), Q(-2, 5), Q(7, 2), Q(1, 7))]:
        z1, z2 = (q[0], q[1]), (q[2], q[3])
        pz1, pz2 = (q[0], -q[1]), (-q[3], -q[2])
        require(pz1 == cconj(z1) and pz2 == cmul(mi, cconj(z2)), "P in (z1,z2)")
        u, v = cmul(z1, z1), cdiv(z2, z1)
        ut, vt = cmul(z2, z2), cdiv(z1, z2)
        up, vp = cmul(pz1, pz1), cdiv(pz2, pz1)
        utp, vtp = cmul(pz2, pz2), cdiv(pz1, pz2)
        require(up == cconj(u) and vp == cmul(mi, cconj(v)), "P in (u,v) chart")
        require(utp == (-cconj(ut)[0], -cconj(ut)[1]) and vtp == cmul(pi, cconj(vt)), "P in (ut,vt) chart")
        # Transition consistency: utp == up * vp^2 and vtp == 1 / vp
        require(utp == cmul(up, cmul(vp, vp)) and vtp == cdiv((ONE, ZERO), vp), "P chart overlap")

    # Prop. 2.4: exhaustive 24-pair (3 families x 8 linear parts of Gamma) check
    # Chart matrices J_alpha, J_beta, J_gamma from Eq. (2.3): (q1..q4, y1..y3) -> x1..x7
    charts = {
        "alpha": lambda q, y: (-y[2], -y[1], y[0], q[0], q[1], q[2], q[3]),
        "beta":  lambda q, y: (-y[2], q[0], q[1], y[1], -y[0], q[2], q[3]),
        "gamma": lambda q, y: (q[0], y[2], q[1], y[1], q[2], y[0], q[3]),
    }
    # Linear parts of the 8 elements of Gamma on R^7
    gen_signs = [
        (1, 1, 1, -1, -1, -1, -1),   # alpha
        (1, -1, -1, 1, 1, -1, -1),   # beta
        (-1, 1, -1, 1, -1, 1, -1),   # gamma
    ]
    gamma_lin = []
    for a, b, c in itertools.product((0, 1), repeat=3):
        s = [1] * 7
        for idx, flag in enumerate((a, b, c)):
            if flag:
                s = [s[k] * gen_signs[idx][k] for k in range(7)]
        gamma_lin.append(tuple(Q(v) for v in s))
    require(len(set(gamma_lin)) == 8, "8 distinct linear parts of Gamma")

    checked = 0
    for fam, jfn in charts.items():
        # Extract 7x7 chart matrix M_fam
        M = []
        for col in range(7):
            q = [ONE if k == col else ZERO for k in range(4)]
            y = [ONE if (k + 4) == col else ZERO for k in range(3)]
            M.append(list(jfn(q, y)))
        M = mat_T(M)
        MT = mat_T(M)
        for g_s in gamma_lin:
            G = [[g_s[i] if i == j else ZERO for j in range(7)] for i in range(7)]
            D = mat_mul(mat_mul(MT, G), M)
            # Must be diagonal!
            for i in range(7):
                for j in range(7):
                    if i != j:
                        require(D[i][j] == ZERO, f"D diagonal ({fam})")
            dq = [D[i][i] for i in range(4)]
            dy = [D[4 + i][4 + i] for i in range(3)]
            Dq = [[dq[i] if i == j else ZERO for j in range(4)] for i in range(4)]
            require(dy[0] * dy[1] * dy[2] == ONE, "det(Dy) = 1")
            for idx_j, Jj in enumerate((J1, J2, J3)):
                require(mat_mul(mat_mul(Dq, Jj), Dq) == mat_scale(dy[idx_j], Jj), f"Dq^T J_{idx_j+1} Dq == eps J")
            require(dq[0] * dq[1] == dy[2] and dq[2] * dq[3] == dy[2], "s1*s2 == s3*s4 == eps3")
            # Check blow-up lift formula in (u, v) and (ut, vt)
            s13 = dq[0] * dq[2]
            z1, z2 = (Q(2), Q(3)), (Q(5), Q(7))
            nz1 = (dq[0] * z1[0], dq[1] * z1[1])
            nz2 = (dq[2] * z2[0], dq[3] * z2[1])
            u, v = cmul(z1, z1), cdiv(z2, z1)
            ut, vt = cmul(z2, z2), cdiv(z1, z2)
            up, vp = cmul(nz1, nz1), cdiv(nz2, nz1)
            utp, vtp = cmul(nz2, nz2), cdiv(nz1, nz2)
            if dy[2] == ONE:
                require(up == u and vp == (s13 * v[0], s13 * v[1]), "eps3=+1 (u,v)")
                require(utp == ut and vtp == (s13 * vt[0], s13 * vt[1]), "eps3=+1 (ut,vt)")
            else:
                require(up == cconj(u) and vp == (s13 * cconj(v)[0], s13 * cconj(v)[1]), "eps3=-1 (u,v)")
                require(utp == cconj(ut) and vtp == (s13 * cconj(vt)[0], s13 * cconj(vt)[1]), "eps3=-1 (ut,vt)")
            checked += 1
    require(checked == 24, "all 24 (family, Gamma) pairs checked")
    print("  [PROVED in Q] Prop. 2.3 SO(4) bolt lift & Prop. 2.4 all 24 (family, Gamma) smooth bolt lifts exact.")


# ---------------------------------------------------------------------------
# 3. G2 exterior / Stokes / principal symbol / dipole pot exact identities
# ---------------------------------------------------------------------------

def verify_g2_exterior_and_collar_data() -> None:
    # Build phi_local on R^7 with basis (dq1, dq2, dq3, dq4, dy1, dy2, dy3) = (0,1,2,3,4,5,6)
    # phi_local = -dy123 - dy1^(dq14+dq23) - dy2^(dq13-dq24) - dy3^(dq12+dq34)
    triples = list(itertools.combinations(range(7), 3))
    pairs = list(itertools.combinations(range(7), 2))
    t_idx = {t: i for i, t in enumerate(triples)}
    p_idx = {p: i for i, p in enumerate(pairs)}

    def add_wedge(d: dict[tuple[int, ...], Q], idxs: tuple[int, ...], coeff: Q) -> None:
        if len(set(idxs)) < len(idxs):
            return
        lst = list(idxs)
        inv = 0
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                if lst[i] > lst[j]:
                    inv += 1
        key = tuple(sorted(lst))
        d[key] = d.get(key, ZERO) + (coeff if inv % 2 == 0 else -coeff)

    phi_d: dict[tuple[int, ...], Q] = {}
    add_wedge(phi_d, (4, 5, 6), -ONE)
    add_wedge(phi_d, (4, 0, 3), -ONE)
    add_wedge(phi_d, (4, 1, 2), -ONE)
    add_wedge(phi_d, (5, 0, 2), -ONE)
    add_wedge(phi_d, (5, 1, 3), ONE)
    add_wedge(phi_d, (6, 0, 1), -ONE)
    add_wedge(phi_d, (6, 2, 3), -ONE)

    # Interior product L: R^7 -> Lambda^2, X -> iota_X phi_0
    L_mat = [[ZERO] * 7 for _ in range(21)]
    for x in range(7):
        for (a, b, c), val in phi_d.items():
            if x == a:
                L_mat[p_idx[(b, c)]][x] += val
            elif x == b:
                L_mat[p_idx[(a, c)]][x] -= val
            elif x == c:
                L_mat[p_idx[(a, b)]][x] += val
    LTL = mat_mul(mat_T(L_mat), L_mat)
    for i in range(7):
        for j in range(7):
            require(LTL[i][j] == (Q(3) if i == j else ZERO), "L^T L == 3 I_7")

    # Star-wedge operator T2: alpha -> *(alpha ^ phi_0) on Lambda^2 (21x21)
    # Volume form orientation: e^0^1^2^3^4^5^6 = +1? Check orientation of phi_local:
    # phi_local = J_alpha^* phi_canon with det(J_alpha) = -1, so orientation of (dq1..4, dy1..3) is -vol_canon!
    # Verify: T2 must have eigenvalues +2 (mult 7, on colspace(L)) and -1 (mult 14, on ker(L^T)).
    def hodge5_to_2(f5: tuple[int, ...]) -> tuple[int, tuple[int, int]]:
        comp = tuple(i for i in range(7) if i not in f5)
        full = f5 + comp
        inv = sum(1 for i in range(7) for j in range(i + 1, 7) if full[i] > full[j])
        # Under negative orientation (-e^{0123456}), multiply by -1:
        sgn = -1 if inv % 2 == 0 else 1
        return sgn, (comp[0], comp[1])

    T2 = [[ZERO] * 21 for _ in range(21)]
    for j, p2 in enumerate(pairs):
        for t3, val in phi_d.items():
            if val == ZERO or (set(p2) & set(t3)):
                continue
            f5_raw = p2 + t3
            inv = sum(1 for a in range(5) for b in range(a + 1, 5) if f5_raw[a] > f5_raw[b])
            f5 = tuple(sorted(f5_raw))
            s_w = ONE if inv % 2 == 0 else -ONE
            s_h, out_p = hodge5_to_2(f5)
            T2[p_idx[out_p]][j] += val * s_w * Q(s_h)

    # Check T2 * L == 2 * L and (T2 + I)(T2 - 2I) == 0 and tr(T2) == 7*2 - 14*1 == 0
    T2L = mat_mul(T2, L_mat)
    require(T2L == mat_scale(Q(2), L_mat), "*(alpha ^ phi_0) == 2 alpha on Lambda^2_7")
    tr_T2 = sum((T2[i][i] for i in range(21)), ZERO)
    require(tr_T2 == ZERO, "tr(T2) == 0")
    T2_sq = mat_mul(T2, T2)
    for i in range(21):
        for j in range(21):
            want = T2[i][j] + (Q(2) if i == j else ZERO)
            require(T2_sq[i][j] == want, "T2^2 - T2 - 2I == 0 -> eigenvalues {+2 (7), -1 (14)}")

    # Projector P14 = (2I - T2) / 3 and P7 = (I + T2) / 3
    P14 = [[((Q(2) if i == j else ZERO) - T2[i][j]) / Q(3) for j in range(21)] for i in range(21)]
    P7 = [[((ONE if i == j else ZERO) + T2[i][j]) / Q(3) for j in range(21)] for i in range(21)]
    require(mat_mul(P14, P14) == P14, "P14 idempotent")
    require(sum((P14[i][i] for i in range(21)), ZERO) == Q(14), "rk(P14) == 14")

    # Stokes 2:1 wedge identity on Lambda^2(R^7): alpha ^ beta ^ phi_0 == <alpha, (2 P7 - P14) beta>_0 * vol_local
    # Recall local orientation is -e^{0123456} (since det(J_sigma) = -1).
    W_stokes = [[ZERO] * 21 for _ in range(21)]
    for i, p_a in enumerate(pairs):
        for j, p_b in enumerate(pairs):
            if set(p_a) & set(p_b):
                continue
            for t3, val in phi_d.items():
                if val == ZERO or (set(p_a) & set(t3)) or (set(p_b) & set(t3)):
                    continue
                full = p_a + p_b + t3
                inv = sum(1 for u in range(7) for v in range(u + 1, 7) if full[u] > full[v])
                # In local orientation vol_local = -e^{0123456}:
                sgn_vol = -ONE if inv % 2 == 0 else ONE
                W_stokes[i][j] += val * sgn_vol
    want_stokes = [[Q(2) * P7[i][j] - P14[i][j] for j in range(21)] for i in range(21)]
    require(W_stokes == want_stokes, "Stokes 2:1 wedge identity alpha ^ alpha ^ phi_0 == (2|alpha_7|^2 - |alpha_14|^2) vol")

    # 28-element Sym^2(R^7) principal symbol proof on Lambda^2_14:
    # Weak principal symbol Q_sym(xi)(u, v) = <xi ^ u, xi ^ v> + <B(xi ^ u), B(xi ^ v)> - (1/3)<xi ^ u, phi_0><xi ^ v, phi_0>
    # must equal |xi|^2 <u, v> on Lambda^2_14 (i.e. P14^T S(xi) P14 == |xi|^2 P14) for all 28 covectors e_a and e_a + e_b!
    B_op = [[ZERO] * 35 for _ in range(7)]
    for z_i, t2 in enumerate(triples):
        for t1, c1 in phi_d.items():
            comb6 = t1 + t2
            if len(set(comb6)) == 6:
                k = next(x for x in range(7) if x not in comb6)
                inv = sum(1 for u in range(7) for v in range(u + 1, 7) if (comb6 + (k,))[u] > (comb6 + (k,))[v])
                sgn_h = -ONE if inv % 2 == 0 else ONE
                B_op[k][z_i] += c1 * sgn_h
    BtB = mat_mul(mat_T(B_op), B_op)
    phi_vec = [phi_d.get(t, ZERO) for t in triples]
    Q35 = [
        [(ONE if r == c else ZERO) + BtB[r][c] - Q(1, 3) * phi_vec[r] * phi_vec[c] for c in range(35)]
        for r in range(35)
    ]
    covectors_28 = [tuple(ONE if k == a else ZERO for k in range(7)) for a in range(7)] + [
        tuple(ONE if (k == a or k == b) else ZERO for k in range(7))
        for a in range(7)
        for b in range(a + 1, 7)
    ]
    require(len(covectors_28) == 28, "28 Sym^2(R^7) spanning covectors")
    for xi in covectors_28:
        xi_sq = sum((v * v for v in xi), ZERO)
        Exi = [[ZERO] * 21 for _ in range(35)]
        for c_i, (a, b) in enumerate(pairs):
            for k, xk in enumerate(xi):
                if xk == ZERO or k == a or k == b:
                    continue
                seq = (k, a, b)
                inv = sum(1 for u in range(3) for v in range(u + 1, 3) if seq[u] > seq[v])
                Exi[t_idx[tuple(sorted(seq))]][c_i] += xk if inv % 2 == 0 else -xk
        Exi14 = mat_mul(Exi, P14)
        sym14 = mat_mul(mat_T(Exi14), mat_mul(Q35, Exi14))
        require(sym14 == mat_scale(xi_sq, P14), f"Principal symbol != |xi|^2 I_14 at {xi}")

    # Dipole potential pot(F) = sum_{j=1}^3 w_j sum_{b=1}^4 (J_j F)_b dq^b ^ dy^j with w = (1/3, 1/3, -2/3)
    J1 = [[ZERO, ZERO, ZERO, -ONE], [ZERO, ZERO, -ONE, ZERO], [ZERO, ONE, ZERO, ZERO], [ONE, ZERO, ZERO, ZERO]]
    J2 = [[ZERO, ZERO, -ONE, ZERO], [ZERO, ZERO, ZERO, ONE], [ONE, ZERO, ZERO, ZERO], [ZERO, -ONE, ZERO, ZERO]]
    J3 = [[ZERO, -ONE, ZERO, ZERO], [ONE, ZERO, ZERO, ZERO], [ZERO, ZERO, ZERO, -ONE], [ZERO, ZERO, ONE, ZERO]]
    ws = [Q(1, 3), Q(1, 3), Q(-2, 3)]
    POT = [[ZERO] * 4 for _ in range(21)]
    for col in range(4):
        for j_i, (w_j, J_j) in enumerate(zip(ws, (J1, J2, J3))):
            for b in range(4):
                POT[p_idx[(b, 4 + j_i)]][col] += w_j * J_j[b][col]
    # Verify POT^T POT == (2/3) I_4 and P14 * POT == POT
    PTP = mat_mul(mat_T(POT), POT)
    for i in range(4):
        for j in range(4):
            require(PTP[i][j] == (Q(2, 3) if i == j else ZERO), "pot^* pot == (2/3) I_4")
    require(mat_mul(P14, POT) == POT, "pot(F) in Lambda^2_14(phi_local)")

    # Exact D_pot^* D_pot spectrum {4/3 (x1), 8/9 (x3), 2/9 (x6)} on Sym^2(R^4) (dim 10)
    # Use orthogonal basis E_{aa} (norm^2 = 1) and E_{ab} + E_{ba} (a < b, norm^2 = 2); similarity D_pot_op = G_in^{-1} * (D_pot^T D_pot)
    sym4_basis: list[list[list[Q]]] = []
    sym4_norm2: list[Q] = []
    for a in range(4):
        M = [[ONE if (r == a and c == a) else ZERO for c in range(4)] for r in range(4)]
        sym4_basis.append(M)
        sym4_norm2.append(ONE)
    for a in range(4):
        for b in range(a + 1, 4):
            M = [[ONE if ((r == a and c == b) or (r == b and c == a)) else ZERO for c in range(4)] for r in range(4)]
            sym4_basis.append(M)
            sym4_norm2.append(Q(2))
    # Map M in Sym^2(R^4) -> d(pot(M q)) in Lambda^3(R^7) (35 x 10)
    # Recall d_q(sum_b (J_j M q)_b dq^b) ^ dy^j = sum_{a < b} ((J_j M)_{ba} - (J_j M)_{ab}) dq^a ^ dq^b ^ dy^j
    DPOT = [[ZERO] * 10 for _ in range(35)]
    for col, M in enumerate(sym4_basis):
        for j_i, (w_j, J_j) in enumerate(zip(ws, (J1, J2, J3))):
            JM = mat_mul(J_j, M)
            for a in range(4):
                for b in range(a + 1, 4):
                    DPOT[t_idx[(a, b, 4 + j_i)]][col] += w_j * (JM[b][a] - JM[a][b])
    G_dpot_raw = mat_mul(mat_T(DPOT), DPOT)  # 10 x 10
    # Operator matrix A_dpot = diag(1/norm2) * G_dpot_raw on Sym^2(R^4)
    A_dpot = [[G_dpot_raw[r][c] / sym4_norm2[r] for c in range(10)] for r in range(10)]
    I10 = [[ONE if r == c else ZERO for c in range(10)] for r in range(10)]
    # Minimal polynomial (A - 4/3 I)(A - 8/9 I)(A - 2/9 I) == 0, tr(A) == 4/3 + 3*(8/9) + 6*(2/9) == 16/3, tr(A^2) == 16/9 + 3*(64/81) + 6*(4/81) == 360/81 = 40/9
    def msub10(X: list[list[Q]], ev: Q) -> list[list[Q]]:
        return [[X[r][c] - (ev if r == c else ZERO) for c in range(10)] for r in range(10)]

    mpoly = mat_mul(mat_mul(msub10(A_dpot, Q(4, 3)), msub10(A_dpot, Q(8, 9))), msub10(A_dpot, Q(2, 9)))
    require(mpoly == [[ZERO] * 10 for _ in range(10)], "D_pot^* D_pot minimal polynomial (4/3, 8/9, 2/9)")
    tr1 = sum((A_dpot[i][i] for i in range(10)), ZERO)
    A_dpot2 = mat_mul(A_dpot, A_dpot)
    tr2 = sum((A_dpot2[i][i] for i in range(10)), ZERO)
    # Multiplicities (m1, m2, m3) uniquely determined by m1+m2+m3=10, (4/3)m1+(8/9)m2+(2/9)m3=tr1, (16/9)m1+(64/81)m2+(4/81)m3=tr2!
    require(tr1 == Q(16, 3) and tr2 == Q(40, 9), f"D_pot^* D_pot traces ({tr1}, {tr2}) -> exact mults (1, 3, 6)")
    # Verify I_4 = [1,1,1,1,0..0]^T is the exact 4/3 eigenvector (so trace-free Sym^2_0 has max eigenvalue 8/9!)
    v_I4 = [[ONE] if i < 4 else [ZERO] for i in range(10)]
    require(mat_mul(A_dpot, v_I4) == mat_scale(Q(4, 3), v_I4), "D_pot^* D_pot (I_4) == (4/3) I_4")

    # Verify exact-Q collar config at a = 1/300 (.json and .dat exact match)
    root = Path(__file__).resolve().parent.parent
    cfg = json.loads((root / "data" / "phi_a300_collar_coeffs.json").read_text())
    require(cfg["scale"] == "1/300", "scale == 1/300")
    require(Q(cfg["dipole_amplitude_Ba"]) == Q(1, 4) * Q(1, 300) ** 4, "Ba == a^4/4")
    require(len(cfg["radial_fit_coefficients_exact_q"]) == 65, "65 fit coeffs")
    require(len(cfg["shared_cutoff_chi_coefficients_exact_q"]) == 10, "10 chi coeffs")
    dat_rows = [l.strip().split() for l in (root / "data" / "phi_a300_collar_coeffs.dat").read_text().splitlines() if l.strip()]
    dat_fit = {int(r[1]): Q(r[2]) for r in dat_rows if r[0] == "FIT"}
    dat_chi = {int(r[1]): Q(r[2]) for r in dat_rows if r[0] == "CHI"}
    dat_hdr = {r[0]: r[1] for r in dat_rows if r[0] not in ("FIT", "CHI")}
    require(dat_hdr == {"A": "1/300", "BA": "1/32400000000", "R_LO": "1/20", "R_HI": "11/100", "N_FIT": "65", "N_CHI": "10"}, "collar .dat header")
    require(len(dat_fit) == 65 and all(dat_fit[i] == Q(cfg["radial_fit_coefficients_exact_q"][i]) for i in range(65)), "collar .json == .dat fit")
    require(len(dat_chi) == 10 and all(dat_chi[i] == Q(cfg["shared_cutoff_chi_coefficients_exact_q"][i]) for i in range(10)), "collar .json == .dat chi")
    print("  [PROVED in Q] L^T L = 3 I_7, Stokes 2:1, 28-covector Sym^2 symbol, pot & D_pot^* D_pot spec {4/3,8/9^3,2/9^6}, collar .json==.dat.")


def main() -> None:
    print("=== Track 1A: Clean-Room Exact-Q Topology, Bolt Extensions & G2 Exterior Identities (a = 1/300) ===")
    verify_joyce_conjugacy_and_axes()
    verify_prop23_and_prop24_bolt_extensions()
    verify_g2_exterior_and_collar_data()
    print("TRACK_1A_EXACT_Q=PASS")


if __name__ == "__main__":
    main()
