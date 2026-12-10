# Frozen Output Contract: Step 4 Clean-Room Smooth Trial (`a = 1/300`)

At bolt scale $a = 1/300$, the dipole amplitude $B_a = a^4/4 = 1/32{,}400{,}000{,}000$ reduces the true background torsion $\sup_M |\tau(\phi_a)|_g$ by $(300/250)^4 = 1296/625 \approx 2.0736\times$ relative to $a = 1/250$ (true pointwise peak $\approx 8.24 \times 10^{-6}$, certified continuum upper bound $< 3.0 \times 10^{-5}$).

Consequently, we select the exact globally smooth zero trial two-form:
$$\tilde{u} \;\equiv\; 0 \;\in\; C^\infty_{\mathrm{inv}}(M, E),$$
which eliminates all piecewise radial/chart seams, warped coordinates, Hermite bridges, B-spline knots, binary64 modal caches, and unproved interface-regularity premises from Step 4.

Because $\tilde{u} \equiv 0$ identically on $M$:
- $d\tilde{u} \equiv 0$ and $\nabla d\tilde{u} \equiv 0$, so $N_s(d\tilde{u}) = 0 =: W$ for every chord scale $s > 0$;
- $\mathcal{L}\tilde{u} \equiv 0$ pointwise in $C^\infty_{\mathrm{inv}}(M, E)$ with zero distributional interface measure and $A\mathcal{L}\tilde{u} = 0 = \tilde{u}$;
- $\|\tau - \mathcal{L}\tilde{u}\|_{\infty, g} = \sup_{x \in M} |\tau(\phi_a)(x)|_{g(x)}$.

## Producer & Downstream Consumers

- **Producer:** `step04_trial/cert_step04_trial_a300.c` (outward-rounded 192-bit MPFR, consuming `data/phi_a300_collar_coeffs.dat` and `data/step02_jets_a300.dat`), supported by pure exact-$\mathbb{Q}$ algebraic proofs in `step04_trial/test_step04_identities_exact.py`.
- **Outputs:** `data/step04_trial_a300.dat` and `data/step04_summary_a300.json`.
- **Consumers:** Step 15 exact rational contraction witness (`W_Q`, `D0_Q`) and Phase 5 Lean 4 assembly.

## Required Keys in `data/step04_trial_a300.dat`

- `A_SCALE`: `1/300`
- `TRIAL_KIND`: `ZERO_SMOOTH_EXACT`
- `W_EXACT_Q`: `0/1`
- `D0_CERT_Q`: exact canonical rational `p/q` certified upper bound on $\sup_M |\tau(\phi_a) - \mathcal{L}\tilde{u}|_g$
- `D0_CAP_Q`: exact rational target cap (`3/100000 = 0.000030`) verified via exact `mpfr_cmp_q`
- `STRATUM_CORE_Q`: `0/1` on $C = \{1/300 \le R \le 1/20\}$ ($\phi_a = \phi_{\mathrm{EH},a}$ torsion-free)
- `STRATUM_COLLAR_Q`: exact rational upper bound across all 600 contiguous closed collar cells partitioning $[1/20, 11/100]$
- `STRATUM_OUTER_TUBE_Q`: exact rational upper bound on $[11/100, 3/25]$
- `STRATUM_FAR_EXT_Q`: exact rational upper bound on $[3/25, 8]$ (covering all $R \ge 3/25$ on $M$)
