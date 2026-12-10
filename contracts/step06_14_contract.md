# Phase 4 Clean-Room Contract: Differentiated Inverse Bound $N_s(dT\omega) \le \kappa N_s(\omega)$ (Steps 6-14 at $a = 1/300$)

## 1. Geometric Parameters and Domain Partition
- **Bolt scale:** $a = 1/300$.
- **Chord scale:** $s = 1/12000$ ($s / a = 1/40$, model torus period $L = 1 / (2a) = 150$ in bolt units $a = 1$).
- **Exact Eguchi-Hanson core:** $R \in [1/300, 1/20]$ ($\rho = R / a \in [1, 15]$).
- **Four-zone point and transported-pair cover of $M$:**
  1. **Core zone:** points $R \in [1/300, 498/10000]$ ($\rho \in [1, 14.94]$); chords with $r_- = \min(R(x), R(y)) \in [1/300, 498/10000)$ (both endpoints inside $\{R \le 499/10000\}$, $\rho \le 14.97$).
  2. **Low noncore zone:** points $R \in [498/10000, 999/10000]$; chords with $r_- \in [498/10000, 999/10000)$.
  3. **Adjacent noncore zone:** points $R \in [999/10000, 144003/1000000]$; chords with $r_- \in [999/10000, 120002/1000000)$.
  4. **Far noncore zone:** points $R \in [144/1000, 1/2]$; chords with $r_- \in [120002/1000000, 1/2]$.
  Every point of $M$ lies in at least one closed point zone (with positive overlap $[144/1000, 144003/1000000]$ at the outer seam and exact joins at $498/10000$ and $999/10000$), and every minimizing geodesic chord of length $0 < d_g(x, y) \le s = 1/12000$ lies in a unique pair zone by $r_-$.

## 2. Clean-Room Zero-Receipt Closure Architecture
Every numerical constant entering $\kappa$ is certified 100% from scratch (`archived_receipts_used = 0`, `R9 = 0`, zero `.npz` files, zero IEEE-754 floating-point bounds in any certified check):

1. **Exact-$\mathbb{Q}$ Algebra, Local Driven Ball, and Parametrix Proofs (Pure Python `fractions.Fraction`):**
   - `step06_09_core_model/test_step06_exact_a300.py`:
     - Exact $35 \times 35$ $G_2$ Calderón-Zygmund contact matrix $T_0$ satisfying $T_0(T_0 - I)(T_0 - \frac{7}{3}I) = 0$, spherical means $\frac{784}{81} I_{35} - \operatorname{mean}_{S^6} S(n)^2 \succeq 0$ and $\frac{9800}{99} I_{35} - \operatorname{mean}_{S^6} D_e^2 \succeq 0$,
     - Exact rational $LDL^T$ positive-semidefiniteness certificate across dyadic radial panels proving the flat tapered-ball pair constant $G_{\mathrm{flat}} = B + F \le 1043397/100000$,
     - Exact rational local driven-ball staircase at $a = 1/300, s = 1/12000$ certifying local $H_\eta$ and $P_\eta$ ball errors $e(s)$, $e(3s/2)$, $M_{\mathrm{loc}}$, and $O_{\mathrm{loc}}$.
   - `step06_09_core_model/test_step08_parametrix_exact_a300.py`:
     - Exact $\mathrm{EH}_1$ Cartan curvature derivatives ($\|\mathrm{Rm}\|_F^2 = 384 R^{-12}$, $\|\nabla \mathrm{Rm}\|_F^2 = 23040 F R^{-14}$, $\|\nabla^2 \mathrm{Rm}\|_F^2 = 23040 (29 R^{-8} - 48 R^{-4} + 21) R^{-16}$),
     - Exact 29-monomial `Q_0` parametrix pole cancellation, 67-monomial `P_3` ($C_3 \le 2180163/10000$), and all 36 Gaussian moment Gram eigenvalue bounds, exported to `data/step06_08_exact_a300.dat`.
   - `step10_14_kappa/test_step10_exact_a300.py`:
     - Exact rational Theorem F $G_2$-flattening constants ($C_3, C_{4a}, C_{4b}$, `act act^T` spectrum $\{2, 6, 9\}$),
     - Exact Kind-2 Peter-Weyl block potential positivity for all $(l, M) \notin \{(0, 0), (1, 0)\}$, polynomial $h(y)$ supersolution, and Bochner commutator spectrum $\{-24, -8, 0, 16, 24\}$ ($9 \cdot \frac{171}{10} \cdot 64 \cdot \frac{11}{10} \cdot \frac{3}{2} = \frac{406296}{25} = 16251.84 > 15360$).

2. **Core Model Field $du_X$ on $X = \mathrm{EH}_1 \times T^3_{150}$ (Steps 7-9, C11 / Outward-Rounded MPFR-192):**
   - On-the-fly 1D radial Chebyshev resolvent solver and outward-rounded MPFR-192 residual, spin-tail, time-rule, distance-cut, and block-energy certifier at the 7 poles $\rho_i \in \{102/100, 11/10, 3/2, 3, 5, 25/2, 29\}$ on $U = \{1 \le \rho \le 180\} \times T^3_{150}$ (zero `.npz` files on disk, zero binary64 error allowances),
   - Exact-integer Bernstein polynomial heat supersolutions + interval late supersolutions + hypergeometric Green continuum comparison across 240 contiguous boxes covering $\rho \in [1, 29]$,
   - Contact spherical Gram + Duhamel remainder + Bernstein semigroup gradient $G(1/50)$ certifying $[du_X]_{1/2, s}$ for all chords in $\rho \in [1, 15]$, exported to `data/step07_09_model_a300.dat` and `data/step07_09_summary_a300.json`.

3. **Undifferentiated Field Bounds, Core Discrepancy, Noncore Enclosures, and Global $\kappa$ Assembly (Steps 10-14, C11 / Outward-Rounded MPFR-192):**
   - Step 11: Zero-receipt certification of `FAR_FIELD`, `A_005`, `CI_FIELD`, `U_CORE` on $M$ and `A1_X`, `A_X`, `B_X` on $X$, plus periodic annulus Kato barriers on $[1/100, 1/10]$ directly from `data/step02_jets_a300.dat` and `data/step01_03_summary_a300.json`.
   - Step 10: Zero-receipt certification of compact-model discrepancy $E = d(u - u_X)$ on $[1/300, 498/10000]$ (point) and $[1/300, 499/10000]$ (pair) via collar corrector $y_\chi$, $R \in \{9/100, 1/10\}$ Green spheres, $(0, 0)$ Bessel channel $E_{00}$, Wigner/Kato core transfer, and Lemma G Bernstein heat gradient.
   - Step 12: Zero-receipt closed-form normal-ball harmonic-replacement staircase (`R9 = 0`) certifying all 6 Noncore point and pair bounds across Low, Adjacent, and Far zones.
   - Steps 13-14: Singlet split $\omega = \frac{f}{\sqrt{7}}\phi_a + \eta$ using certified Phase 3 Step 5 $K$ and Phase 2 $D_0$, four-zone assembly of $\kappa$, and strict Banach contraction gate verification at explicit rational radius $r$.

## 3. Required Exported Artifacts and Downstream Fields (Consumed by Phase 5 Lean 4 Gate)
1. `data/step06_14_kappa_a300.dat` (exact canonical rational `num/den` tokens):
   - `A_SCALE 1/300`
   - `S_CHORD 1/12000`
   - `SINGLET_COST_Q <num/den>`
   - `PT_CORE_Q <num/den>`
   - `PT_LOW_Q <num/den>`
   - `PT_ADJ_Q <num/den>`
   - `PT_FAR_Q <num/den>`
   - `PAIR_CORE_Q <num/den>`
   - `PAIR_LOW_Q <num/den>`
   - `PAIR_ADJ_Q <num/den>`
   - `PAIR_FAR_Q <num/den>`
   - `KAPPA_P_Q <num/den>`
   - `KAPPA_H_Q <num/den>`
   - `KAPPA_Q <num/den>`
   - `WITNESS_R_Q <num/den>`
   - `BANACH_L_Q <num/den>`
   - `BANACH_MARGIN_Q <num/den>`
   - `BANACH_SLOPE_Q <num/den>`
2. `data/step06_14_summary_a300.json`:
   - Full machine-readable breakdown of Step 11 field caps, Step 7-9 7-pole row bounds and model point/pair suprema, Step 10 core discrepancy point/pair suprema, Step 12 Low/Adjacent/Far point/pair suprema, singlet cost, $\kappa$, and Banach fixed-point witness margins.
