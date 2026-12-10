# Step 5 Clean-Room Contract: Plain Inverse Bound $N_s(dAc) \le K \|c\|_{\infty, g}$ at $a = 1/300$

## 1. Geometric Parameters and Norm Definition
- **Bolt scale:** $a = 1/300$.
- **Chord scale:** $s = 1/12000$ ($s / a = 1/40$, preserving the exact bolt-unit chord ratio of $a = 1/250, s = 1/10000$).
- **Exact Eguchi-Hanson core:** $R \in [1/300, 1/20]$.
- **Bolt observation band:** $R \in [a, 7a/5] = [1/300, 7/1500]$ ($w = (R/a)^2 \in [1, 49/25]$).
- **Inner excision ramp:** $[l_{\mathrm{cut}}, h_{\mathrm{cut}}] = [\frac{19}{16}a, \frac{5}{4}a] = [19/4800, 1/240]$.
- **Outer tube comparison face:** $b = 1/25 = 12a$ ($w_b = (b/a)^2 = 144$).
- **Core annulus domain:** $R \in [7/1500, 1/25]$ with inner barrier reference $d_* = 1/240$.
- **Core vs. noncore chord split:** minimizing chords $\gamma$ of length $0 < d_g(x, y) \le s = 1/12000$ with $\min_\gamma R \le r_{\mathrm{buf}} = 449/10000$ remain inside $\{R \le 450/10000\} \subset \{R \le 452/10000\}$; remaining chords have $\min_\gamma R \ge 449/10000$ and flat harmonic balls of radius $\rho_{\mathrm{har}} = 47/10000$ inside $\{R > 1/25\}$.

## 2. Clean-Room Zero-Receipt Closure Architecture
Every numerical operand entering Step 5 is certified 100% from scratch using only:
1. `data/step02_jets_a300.dat` (Phase 1 certified 602-cell cover of $\Omega = \{R \ge 1/20\}$),
2. `data/step01_03_summary_a300.json` (Phase 1 certified $\lambda = 153/2$, $V_{\mathrm{quot}}$, $V_{\mathrm{cell}}$, and Corollary 3.3(b) plain-load $L^2$ bounds),
3. Pure exact-$\mathbb{Q}$ polynomial supersolutions and exterior-algebra identities proved in `step05_plain/test_step05_exact.py`:
   - Orbit complementary ground-state polynomial $H(y) = 1 + 2y + \frac{1}{2}y^3 + \frac{1}{4}y^5 + \frac{1}{6}y^7$ on $y = (a/R)^2 \in [0, 1]$,
   - Scale-universal degree-12 coupled `(1,0)` Bernstein supersolution pairs $(U_a, V_a)$ and $(U_b, V_b)$ on $x \in [0, 1]$.

Specifically:
- **Exterior and padded-domain primitive $(u = Ac)$ and torsion scalar $(q = \langle\tau, u\rangle_g)$:**
  - **Prop. 2.1 outer-face geometry ($r_b = 1/8$):** Because distinct lifted axes have Euclidean separation $\ge 1/4$, any point $x$ in the home cylinder $\{R_{\mathrm{home}}(x) \le 1/8\}$ satisfies $R_{\mathrm{other}}(x) \ge 1/4 - R_{\mathrm{home}}(x) \ge 1/8 \ge R_{\mathrm{home}}(x)$ for every other axis, so $R_{\mathrm{global}}(x) = R_{\mathrm{home}}(x)$ identically on $\{R_{\mathrm{home}} \le 1/8\}$ and on its outer face $\{R_{\mathrm{home}} = 1/8\}$.
  - On $\{R_{\mathrm{global}} \ge 1/8\}$, an exact flat-torus Green representation on the half-period torus $T^7_{1/2} = (\mathbb{R}/\frac{1}{2}\mathbb{Z})^7$ (with radial cutoff ramp $\eta$ on $[3/100, 9/200]$ inside the exact EH core, heat split $T_s = 1/250$, near ball $B_{1/20}(x_*) \subset \{R_{\mathrm{global}} \ge 3/40\}$, and padded Poisson-ball gradient at $r_{75} = 1/75$ on $\{R \ge 9/200\}$) coupled with the $[1/100, 1/8]$ radial Kato annulus barriers solves a $2\times 2$ linear inequality certifying $(A_{1/8}, U_{0.045})$ directly from Corollary 3.3(b) and $B_{0.01}$.
  - On $[2a, 1/20]$ and singleton $R_i = 3a = 1/100$, the separated axial and complementary Green-column bound (`S0394`) with $H(y)$, outer face $r_b = 1/8$, and home-relative collar jets on $[1/20, 1/8]$ bounds the fixed-tangent orbit RMS $B_{0.01}$ and $U_{\mathrm{orb}}$.
  - On $[1/100, 1/8]$, the radial Kato barriers $w(R) = 1 - \frac{81}{40}x(R) - R^2/2 \ge \frac{619}{640}$ and $B(R) = R^{-2} - 64 + 200((1/8)^2 - R^2)$ transfer $(A_{1/8}, B_{0.01})$ to $U_{0.05} = \sup_{R \ge 1/20}|u|_g$ and $U_{0.045} = \sup_{R \ge 9/200}|u|_g$.
  - Padded-ball elliptic gradient bounds on $\{R \ge 1/20\}$ (`padded_gradient` at half-radius $r_{\mathrm{ball}} = 3/1250$, $2 r_{\mathrm{ball}} = 3/625 < 1/200$) yield global caps $Q_0 = \sup_M |q|$ and $Q_1 = \sup_{\Omega} |dq|_0$ (with $q \equiv 0$ on $\{R \le 1/20\}$).
- **Self-consistent scaling box $(P_K, H_K)$:**
  - Simultaneous strict inequalities on the rescaled unit-load field $Y' = Y / \max(1, p_Y/P_K, h_Y/H_K)$ across:
    1. Uniform $R = 1/25$ face trace $T_{\mathrm{face}}(P_K, H_K)$ (7-term cutoff decomposition splitting $-\frac{1}{3}L_g dq = -\frac{1}{3}L_0 dq - \frac{1}{3}(L_g - L_0)dq$, bounding $-\frac{1}{3}(L_g - L_0)dq$ inside the bounded two-form flux via $\frac{1}{3}J_{\mathrm{op}} Q_1$, bounding the scalar-Hessian term $-\frac{1}{3}L_0 dq$ in closed form from $Q_0$ via two integrations by parts on $T^7$, and adding the cover-independent principal flux $c_p P_K + c_h H_K$),
    2. Bolt point bound on $[1/300, 7/1500]$ across 97 contiguous $w$-cells (orthogonal rank-26 $S_{\mathrm{part}} + T_{\mathrm{face}}$ and rank-9 positive-angular + coupled `(1,0)` + global axial `(0,0)` return, with $-\frac{1}{3}L_0 dq$ priced in closed form from $Q_0$),
    3. Core annulus Kato barrier on $[7/1500, 1/25]$,
    4. Noncore point bound on $\{R \ge 1/25\}$,
    5. Core rough-heat pair bound ($r_- \le 449/10000$) and noncore compensated pair bound ($r_- \ge 449/10000$).

## 3. Required Exported Artifacts and Downstream Fields
1. `data/step05_plain_a300.dat` (exact canonical rational `num/den` tokens):
   - `A_SCALE 1/300`
   - `S_CHORD 1/12000`
   - `K_INF_Q <num/den>`
   - `K_HALF_Q <num/den>`
   - `K_TOTAL_Q <num/den>`
   - `T_FACE_Q <num/den>`
   - `Q0_MAX_Q <num/den>`
   - `Q1_MAX_Q <num/den>`
   - `PT_BOLT_Q <num/den>`
   - `PT_ANNULUS_Q <num/den>`
   - `PT_NONCORE_Q <num/den>`
   - `PAIR_CORE_Q <num/den>`
   - `PAIR_NONCORE_Q <num/den>`
2. `data/step05_summary_a300.json`:
   - Human-readable and exact rational summary of all regional suprema, margins below $(K_\infty, K_{1/2})$, worst bolt cell index, and Banach budget check $K D_0 \ll 0.00078$.
