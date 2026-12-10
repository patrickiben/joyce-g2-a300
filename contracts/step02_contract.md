# Frozen Output Contract: Step 2 Clean-Room Jet Cover (`a = 1/300`)

Every downstream consumer (Step 1, Step 3, Step 5, Step 11, Step 12 Low-band, Step 13 Adjacent/Far noncore) reads `data/step02_jets_a300.dat` and `data/step02_summary_a300.json`, produced solely by `step02_jets/cert_step02_jets_a300.c` in outward-rounded MPFR-192 arithmetic.

## Required Global Scalars (Exact Rational Strings `p/q`, Outward-Rounded Upward Ceilings)

- `A_SCALE`: `1/300`
- `B_CORE`: `1/20`
- `K_EXT_ALL`: global upper bound on physical length distortion $k_g = \max(\|g^{1/2}\|, \|g^{-1/2}\|)$ over $\Omega = \{R \ge 1/20\}$
- `K_FAR`: upper bound on $k_g$ over the far region $\{R \ge 3/25\}$
- `GAMMA_EXT_ALL`: global upper bound on flat-frame Christoffel Hilbert-Schmidt norm $|\Gamma|_{\mathrm{HS}} = (\sum_{i,j,k} (\Gamma^i_{jk})^2)^{1/2}$ over $\Omega$
- `RM_EXT_ALL`: global upper bound on ordered four-index Hilbert-Schmidt Riemann norm $|\mathrm{Rm}|_{\mathrm{HS}}$ in a $g$-orthonormal frame over $\Omega$
- `TAU2_EXT_ALL`: global upper bound on physical squared torsion $|\tau|_g^2$ over $\Omega$
- `DELTA_FAR`: upper bound on flat three-form deviation $|\phi_a - \phi_{\mathrm{canon}}|_0$ over $\{R \ge 3/25\}$

## Required 602 Contiguous Closed Radial Cells (`JET` records)

Contiguous closed partition of $[1/20, 8]$ covering 100% of $\Omega = \{R \ge 1/20\}$ with zero gaps:
- Cells `0..599`: 600 uniform contiguous closed cells of width `1/10000` partitioning the transition collar $[1/20, 11/100]$ (`[500/10000, 501/10000], ..., [1099/10000, 1100/10000]`; exact knots at `600/10000 = 0.06` and `1000/10000 = 0.10`, with adaptive exact bisection union up to depth 4 where curvature peaks).
- Cell `600`: outer tube $[11/100, 3/25]$.
- Cell `601`: far exterior $[3/25, 8]$ (internally split rigorously into $[3/25, 1/8]$ and $[1/8, 1/2]$ and merged by componentwise maximum, covering all $R \ge 3/25$ on $M$ since $R(M) \subseteq [a, 1/2]$).

Each `JET` record carries exact upward-rounded rational upper bounds:
`JET R_lo R_hi d0_phi d1_phi d2_phi c0_g c1_g c2_g k_g Gamma Rm tau2`

where:
- `d0_phi` $\ge \sup |\phi_a - \phi_{\mathrm{local}}|_0$ (increasing-wedge Euclidean norm on $\Lambda^3$)
- `d1_phi` $\ge \sup |D_{\mathrm{flat}}\phi_a|_0$ (Frobenius norm over 7 flat derivatives $\times$ 35 form components)
- `d2_phi` $\ge \sup |D^2_{\mathrm{flat}}\phi_a|_0$ (Frobenius norm over $7 \times 7$ Hessian $\times$ 35 components)
- `c0_g` $\ge \sup |g - g_0|_{\mathrm{HS}}$
- `c1_g` $\ge \sup |D_{\mathrm{flat}} g|_{\mathrm{HS}}$
- `c2_g` $\ge \sup |D^2_{\mathrm{flat}} g|_{\mathrm{HS}}$
- `k_g` $\ge \sup \max(\|g^{1/2}\|, \|g^{-1/2}\|)$
- `Gamma` $\ge \sup |\Gamma|_{\mathrm{HS}}$
- `Rm` $\ge \sup |\mathrm{Rm}|_{\mathrm{HS}}$ (in $g$-orthonormal frame)
- `tau2` $\ge \sup |\tau|_g^2$
