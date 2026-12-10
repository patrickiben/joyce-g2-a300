# Study Guide: Proving a Closed Torsion-Free G2 Metric Exists at a = 1/300

> **G14 RELEASE NOTICE (OPEN HUMAN ROWS): Locked to G12-frozen manuscript (paper_a300.tex SHA-256 5ca342cf10e2; paper_a300.pdf SHA-256 e2492d3fa781; 2026-12-09). Machine checks green; human G12 read-through, human G14 claim review, human plain-language audience review, and human 12-item transfer assessment remain PENDING.**

## Start Here: What This Guide Gives You

This study guide is a complete, self-contained guided tour of Patrick Iben's *A self-contained computer-assisted existence proof for a metric of full G2 holonomy on a closed Joyce manifold at a = 1/300* (`paper_a300.tex`, 635 lines, 17 pages A4). It is written for a numerate reader with college calculus and linear algebra who has never studied G2 geometry, Eguchi-Hanson spaces, or interval-arithmetic computer-assisted proofs. Start with the Plain-English Visual Glossary below so every geometric word is concrete before you meet an equation, then walk through the twelve self-contained lessons in reading order. Every single paragraph, theorem, certificate, and table of the paper is also unpacked one passage at a time in `G2_A300_Companion.md` (`G2_A300_Companion.pdf` and `G2_A300_Companion_Interleaved.pdf`).

## Plain-English Visual Glossary

- **G2 three-form (phi):** A smooth rule on a seven-dimensional space that assigns a signed volume to every triple of tangent directions. Whenever a three-form is 'positive' (non-degenerate in the G2 sense), it uniquely determines both a ruler for measuring lengths and angles (a Riemannian metric g) and a seven-dimensional cross product.
- **Holonomy:** Start at a point with a compass arrow, walk around a closed loop keeping the arrow as straight as curved space allows (parallel transport), and check how much the arrow twisted when you return. The group of all possible loop twists is the holonomy group. Generic 7D spaces have holonomy SO(7); having holonomy inside G2 is a much tighter geometric symmetry that automatically forces Ricci curvature to vanish (a vacuum Einstein metric).
- **Torsion (tau):** A two-form measuring how badly a candidate G2 three-form fails to stay constant under parallel transport. A G2 structure is torsion-free precisely when both d phi = 0 (closed) and d(*_phi phi) = 0 (coclosed).
- **Flat orbifold T^7 / Gamma:** Start with a seven-dimensional box whose opposite walls wrap around (the flat 7-torus T^7), then identify points using three simple reflection-and-shift rules forming a group Gamma of size 8. Everywhere away from fixed sheets, the quotient is locally flat; along 12 fixed three-dimensional tori, the cross-section looks like a sharp four-dimensional cone R^4 / {+-1}.
- **Eguchi-Hanson space and bolt scale a:** A smooth, curved, four-dimensional space with zero Ricci curvature that looks like the cone R^4 / {+-1} far away, but replaces the sharp tip with a smooth tiny two-sphere called the 'bolt'. The bolt scale a > 0 sets the size of that rounded cap (here locked to a = 1/300).
- **Transition collar:** A narrow radial blending band (here R in [1/20, 11/100]) that smoothly joins the exact curved Eguchi-Hanson core (R <= 1/20) to the outer flat torus with periodic dipoles (R >= 11/100) without creating any corner or derivative jump.
- **Coercivity:** A guaranteed positive lower bound on the quadratic energy of a linear differential operator: Q(u, u) >= lambda ||u||^2 (here lambda = 153/2 = 76.5). Coercivity proves the operator never sends a nonzero symmetry-invariant input to zero and can always be inverted cleanly.
- **Banach contraction:** A feedback rule F on a closed ball that maps the ball back inside itself and pulls every pair of inputs strictly closer together (distance shrinks by a factor < 1, here <= 0.917492 < 1). Whenever those two checks hold on a complete space, a unique exact solution must exist inside the ball.
- **Outward-rounded interval arithmetic (MPFR):** Instead of computing one approximate floating-point decimal, every number is stored as a guaranteed low-and-high bracket [lo, hi] where every operation rounds lo down and hi up (here at 192, 256, or 640 bits of precision). Rounding can widen a bracket slightly, but it can never hide a violation of an inequality.
- **Trusted computing base (TCB):** The minimal set of software tools and manual checks you must trust to accept a computer-assisted proof: CPython's exact integers, a standard C11 compiler (checked with both clang and gcc, no fast-math), GMP/MPFR, the Lean 4 kernel, and the correspondence between the prose inequalities and the shipped code.

## Twelve Self-Contained Lessons

### Lesson 1. The Geometric Question: Why Fixing a Concrete Scale a = 1/300 Matters

**Where to look in the paper:** Abstract and Section 1.1 (PDF pages 1-2).

**What happens here:** In 1996, Dominic Joyce built the first compact seven-dimensional manifolds with full holonomy G2 by taking a folded flat seven-torus T^7 / (Z/2)^3, cutting out its twelve singular three-tori, gluing in smooth Eguchi-Hanson caps of size a > 0, and proving that a torsion-free metric exists nearby whenever a is 'sufficiently small'. Because that classical argument is asymptotic as a -> 0+, it never names a concrete numerical scale where the metric is guaranteed to exist. This paper picks one explicit scale, a = 1/300 (with chord scale s = 1/12000), and builds a complete, self-contained computer-assisted existence proof from source code: exact rational collar polynomials over Q, a globally smooth zero trial correction (u_tilde = 0), zero archived continuum receipts, and zero binary64 rounding shortcuts.

**Plain-English picture:** Think of taking a seven-dimensional origami box with twelve sharp creases and sanding each crease into a smooth rounded tube of radius 1/300. Classical math proved this works if the tube is tiny enough, without telling you whether 1/300 or 1/10^100 is small enough. Here we lock the size at 1/300 and certify every error bar from source code until a shrinking feedback rule forces an exact smooth solution.

**Do not accidentally conclude:** Do not mistake a fixed-scale existence proof at a = 1/300 for a closed-form elementary formula for the metric, and do not assume a = 1/300 is the largest scale where a G2 metric exists.

**Self-check:** Because dipole-compensated collar torsion scales like a^4, by what exact rational factor does dipole amplitude B_a = a^4/4 shrink when moving from a = 1/250 to a = 1/300? **Answer:** (250/300)^4 = (5/6)^4 = 625/1296 (roughly 0.482, cutting the dipole amplitude by more than half, which is why the zero trial u_tilde = 0 succeeds at a = 1/300).

### Lesson 2. Main Result and the Four-Bound Fixed-Point Blueprint

**Where to look in the paper:** Sections 1.2 and 1.3, Theorem 1.1, Equations (1.1)-(1.7) (PDF pages 3-4).

**What happens here:** Theorem 1.1 proves that on the closed Joyce resolution M at bolt scale a = 1/300, there exists a smooth symmetry-invariant two-form eta such that phi_tilde = phi_a + d eta is positive, closed (d phi_tilde = 0), and coclosed (d(*_{phi_tilde} phi_tilde) = 0), lying inside the parallel-transported C^{0,1/2} ball N_{1/12000}(phi_tilde - phi_a) <= r = 1/1250 = 0.0008. Rather than attacking the nonlinear PDE directly, Section 1.3 uses Joyce's gauge-fixed formulation to rewrite it as a fixed-point equation w = F(w) = dA(tau) - dT(*Psi(w)) with zero trial u_tilde = 0, where A and T are two linear inverses sharing one symmetric energy form Q(u, v). Closing Banach contraction requires exactly four certified numbers: background torsion defect D0 (Step 4), plain inverse bound K (Step 5), differentiated inverse bound kappa (Steps 6-14), and nonlinear Taylor constants (a0, b0, beta) (Step 1).

**Plain-English picture:** We turn a hard curved PDE into a feedback machine F(w) that takes a candidate correction w and returns a better one. If F(w) never steps outside a ball of radius 1/1250 and always shrinks the distance between any two guesses, a unique exact solution must live inside that ball. The rest of the paper simply certifies the four numbers needed to verify those two shrinking checks.

**Do not accidentally conclude:** Solving the gauge-fixed fixed-point equation F(w) = w only produces a C^{0,1/2} solution with an extra gauge term delta eta; Section 6 is still required to prove smoothness (C^inf) and force delta eta = 0.

**Self-check:** In the parallel-transported norm N_s(v) at s = 1/12000, why must we parallel-transport v(x) along a minimizing geodesic gamma before subtracting it from v(y)? **Answer:** On a curved manifold, three-forms at two distinct points x and y live in different vector spaces (Lambda^3 T*_x M and Lambda^3 T*_y M). Levi-Civita parallel transport P_gamma carries v(x) into the fiber at y so the difference v(y) - P_gamma v(x) is geometrically well defined and metric-invariant.

### Lesson 3. Folding the 7-Torus: 48 Singular Axes and Exact Tube Clearance

**Where to look in the paper:** Section 2.1, Propositions 2.1 and 2.2, Equations (2.1)-(2.3) (PDF pages 4-5).

**What happens here:** The orbifold group Gamma = <alpha_orb, beta_orb, gamma_orb> of order 8 acts on the unit-period flat 7-torus (R/Z)^7. Each generator flips four coordinates and fixes 2^4 = 16 three-tori, while all four products of generators shift at least one fixed coordinate by 1/2 (mod 1) and act freely. This produces 48 lifted singular three-tori forming 12 Gamma-orbits of size 4. Exhaustive exact-rational enumeration of all 48 choose 2 = 1,128 pairs proves the exact minimum squared flat-torus distance between distinct axes is 1/16 (distance 1/4 mod Z^7), so tubes of radius 0.12 < 1/8 never touch. Three explicit signed orthogonal chart matrices J_alpha, J_beta, J_gamma in O(7) align every axis with the exact same local flat model phi_local.

**Plain-English picture:** Before cutting and gluing 48 tubes into a 7D periodic box, you must make sure none of the tubes bump into each other. Checking all 1,128 axis pairs in exact fraction math proves every pair of creases stays at least 1/4 apart. So wrapping each crease in a tube of radius 0.12 leaves safe space between every pair, and three simple sign-and-axis shuffles make all 48 tubes look identical.

**Do not accidentally conclude:** Minimum axis-to-axis distance is 1/4, NOT maximum tube radius; disjoint tubes must stay strictly below half the separation (1/8 = 0.125), which is why the outer tube stops at 0.12.

**Self-check:** Verify why tubes of radius 0.12 around two axes at flat-torus distance 1/4 have positive clearance using exact fractions. **Answer:** Two radii of 12/100 sum to 24/100 = 6/25. Its square is 36/625 = 0.0576, which is strictly below the exact minimum squared separation 1/16 = 0.0625, leaving gap 1/4 - 6/25 = 1/100 = 0.01 between tubes.

### Lesson 4. Smoothing Every Crease: Exact Eguchi-Hanson Cores and Isometry Across the Bolt

**Where to look in the paper:** Section 2.2, Proposition 2.3, Equations (2.4)-(2.6) (PDF pages 5-6).

**What happens here:** Inside normal radius 1/20 around each singular axis, the sharp cone R^4 / {+-1} is replaced by a smooth Eguchi-Hanson core at bolt scale a = 1/300 with F(R) = 1 - a^4/R^4, f = sqrt(F), q_0(R) = R^2/4, and p(R) = R^2 f(R)/4. On the entire core {1/300 <= R <= 1/20}, the background form phi_a is exact, closed, and torsion-free (tau = 0 identically). To use a single standardized heat-kernel solver later (Steps 7-9), Proposition 2.3 constructs an explicit rotation P in SO(4) matching the quaternion triples and checks P directly in the two smooth Eguchi-Hanson blow-up charts (zeta_1, zeta_2) right across the bolt R = a, proving a smooth Riemannian isometry onto {1 <= rho <= 15} x T^3_{150} in bolt units rho = R/a.

**Plain-English picture:** Inside radius 1/20 of each crease, the starting shape has zero error because the Eguchi-Hanson metric is already exact. Later we want to solve a heat equation on one standard rescaled core model where the bolt has radius 1 and the outer wall sits at radius 15. Checking an explicit 4D rotation right inside smooth blow-up coordinates guarantees there is no hidden twist or seam at the bolt tip R = 1/300.

**Do not accidentally conclude:** Verifying that two formulas match for R > a is not enough to prove a smooth isometry on the whole core, because spherical coordinates degenerate at the bolt R = a; the blow-up chart check at zeta_1 = 0 is essential.

**Self-check:** In bolt-scale units rho = R/a with a = 1/300, convert the core outer radius R = 1/20 and the half-period torus length 1/2 into bolt units. **Answer:** rho_outer = (1/20) / (1/300) = 300/20 = 15, and per_bolt = (1/2) / (1/300) = 300/2 = 150, giving {1 <= rho <= 15} x T^3_{150}.

### Lesson 5. Exact-Rational Collar Gluing, Periodic Ewald Dipoles, and 602 Exterior Cells

**Where to look in the paper:** Sections 2.3 and 2.4, Propositions 2.4-2.5, Certificate 2.6, Equations (2.7)-(2.9) (PDF pages 6-8).

**What happens here:** Between the exact core (R <= 1/20) and the outer flat region (R >= 11/100), the transition collar blends the radial potentials using smooth C^inf step/bump cutoffs and fixed exact-rational Chebyshev polynomials P_fit (degree 64) and P_chi (degree 9). Outside R = 11/100, summing the 4D periodic Ewald dipole field E_dip = q/|q|^4 + E_reg(q) with amplitude B_a = a^4/4 = 1/32,400,000,000 over all 48 axes matches and cancels the leading core decay to infinite order at R = 11/100 (Proposition 2.4, checked across all 24 family-and-sign symmetry lifts). Proposition 2.5 converts changes in phi_a into metric distortion k_g <= (1 - 2 epsilon)^(-1/3), Christoffel, Riemann, and torsion bounds. Certificate 2.6 then runs 192-bit MPFR order-4 Taylor jets across 602 closed exterior cells, proving strict positivity (sup |phi_a - phi_0|_0 <= 0.000019871771 << 1/2) and global exterior caps k_g <= 1.000013248197944, |Gamma_g|_HS <= 0.002764432989160, |Rm|_HS <= 1.358309473436988, and |tau|_g^2 <= 0.000000000899253361.

**Plain-English picture:** Joining a curved inner cap to a flat outer box cleanly requires matching not only the height of the surface, but also its slope and decay tail. Adding a tiny periodic dipole ripple across all 48 axes cancels the cap's outer tail, and exact rational curves blend the gap smoothly with zero corners. We then cut the outside into 602 closed slices and enclose every slice with outward-rounded math, proving the glued metric stays nearly flat everywhere outside the cores.

**Do not accidentally conclude:** The formal upper sentinel 8 on the 602nd cell [3/25, 8] does not mean M has points at radius 8; physical clearance satisfies R <= 1/2, and the sentinel safely encloses [3/25, 1/2] using subharmonicity.

**Self-check:** Using Proposition 2.5's distortion bound k_g <= (1 - 2 epsilon)^(-1/3) with epsilon = 0.00002, estimate k_g - 1 to first order and compare with Certificate 2.6's cap 1.000013248. **Answer:** By binomial expansion, (1 - 2 epsilon)^(-1/3) is approximately 1 + (2/3) epsilon = 1 + (2/3)(0.00002) = 1.00001333, matching the certified 192-bit cap 1.000013248197944.

### Lesson 6. Global L2-Coercivity: Why the Linearized Operator Never Collapses

**Where to look in the paper:** Section 3, Proposition 3.1, Theorem 3.2, Corollary 3.3, Equations (3.1)-(3.3) (PDF pages 8-9).

**What happens here:** Proposition 3.1 shows the linearized gauge-fixed operator L u equals P_14 Delta_g u - (1/3)<tau, u>_g tau and integrates by parts to the symmetric bilinear form Q(u, v). Theorem 3.2 proves global L^2-coercivity Q(u, u) >= (153/2)||u||^2 = 76.5 ||u||^2 for every G_sym-invariant section u in H^1_inv(M, E). The proof splits the Weitzenbock-Bochner identity cleanly between the exact cores C (where 63 exact-Q Sturm minors, G_sym stabilizer selection rules excluding k = 0, and radial Hardy supersolutions give core floor 16 pi^2 - 256/675 >= 157.534411) and the exterior Omega (where harmonic extension across 48 shells gives flat floor 8 pi^2, yielding exterior floor >= 76.524393 > 76.5 in 192-bit MPFR). Corollary 3.3 invokes Lax-Milgram for unique linear inverses Ac and T omega and certifies seven H^1/L^2/L^1 bounds.

**Plain-English picture:** Before you can invert a linear equation safely, you must prove no nonzero wave can slip through with zero energy. Splitting the manifold into the inner cores and the outside lets us check both pieces separately. Symmetry kills every flat zero-frequency mode, pushing the core energy floor above 157.53 and the exterior floor above 76.52 > 76.5, so both linear solvers exist uniquely and stay tightly bounded.

**Do not accidentally conclude:** Coercivity Q(u, u) >= 76.5 ||u||^2 holds specifically on G_sym-invariant sections, NOT on arbitrary two-forms on M; without symmetry, zero-frequency modes collapse the floor.

**Self-check:** Check the exact core floor formula 16 pi^2 - 256/675 numerically (using pi ~ 3.14159265) and verify why the exterior (76.524) rather than the core (157.534) sets lambda = 76.5. **Answer:** 16 pi^2 is approximately 157.913670 and 256/675 is approximately 0.379259; subtracting gives 157.534411. Because global coercivity takes min(core floor, exterior floor) = min(157.534, 76.524) = 76.524 > 76.5, the exterior is the bottleneck.

### Lesson 7. Zero Trial Defect D0 and the Zero-Receipt Plain Inverse Bound K

**Where to look in the paper:** Sections 4.1 and 4.2, Certificates 4.1 and 4.2, Table 1, Equations (4.1)-(4.2) (PDF pages 9-10).

**What happens here:** Because dipole-compensated collar torsion shrinks like O(a^4), at a = 1/300 we set the trial two-form u_tilde = 0 globally, making W = N_s(d u_tilde) = 0 with zero seams or interface distributions. Table 1 partitions M into four radial strata: exact cores (0/1), 600 collar cells (<= 0.000029987553435), outer tube (<= 3.58 x 10^-10), and far exterior (<= 3.09 x 10^-10), certifying D0 = 3748444179309/125000000000000000 < 3/100000. Step 5 bounds N_s(dAc) <= K ||c||_{inf,g} via a self-consistent scaling-box argument: W^{2,15} regularity and Morrey's embedding give finite sup |du|_g and [du]_{1/2,s}; applying regional bounds to (u/Lambda_box, c/Lambda_box) across 97 bolt cells, Kato annulus barriers, and a flat-torus Green representation on T^7_{1/2} (using R_global = R_home identically on {R_home <= 1/8}) yields strict inequalities forcing Lambda_box = 1 and K = K_inf + K_{1/2} = 13.080532519986.

**Plain-English picture:** Setting the starting trial guess to zero eliminates every complicated stitched mesh from older work and reduces the starting error straight to the collar torsion D0 < 3 x 10^-5. To bound the plain solver A, we run a clever scaling-box check: assume the answer ever exceeded our target caps by some factor Lambda_box > 1, scale it back down into the box, and prove every zone still falls strictly below the caps. That contradiction forces Lambda_box = 1 and locks K = 13.080533 with zero archived shortcuts.

**Do not accidentally conclude:** In Step 5, weak inequalities (<= K_inf) would NOT force Lambda_box = 1; strict inequalities (< K_inf and < K_{1/2}) across every region are required to trigger the contradiction if Lambda_box > 1.

**Self-check:** Compute the base fixed-point defect L = W + K D0 from W = 0, K = 13.080532519986, and D0 = 0.000029987553435, and compare L with the witness radius r = 0.0008. **Answer:** L = 13.080532519986 x 0.000029987553435 = 0.000392253168, which uses just under half (49.0%) of the radius budget r = 0.0008, leaving ample room for nonlinear feedback.

### Lesson 8. Differentiated Inverse Part 1: Injectivity Radius, Local Integrals, and Run-Time Core Model

**Where to look in the paper:** Section 4.3 (Steps 6-9), Table 2 (PDF pages 10-12).

**What happens here:** Bounding N_s(dT omega) <= kappa N_s(omega) is the heaviest analytic stage of the proof. First, splitting omega orthogonally removes its singlet part along phi_a at exact cost SINGLET_COST_Q = 0.000148257761891 per unit P = ||omega||_{inf,g}. Step 6 proves the injectivity radius satisfies r_inj(M, g) >= 1/600 > 0.00166 >> s = 1/12000 (via sectional curvature <= 600^2, convexity of R^2, and Klingenberg's lemma), so short chords never self-intersect, and certifies the exact-Q Calderon-Zygmund contact matrix T_0, flat pair constant G_flat, global prefix GLOBAL_LOCAL_ID_Q = 1.352326043490, and Holder column 39.2557350901. Steps 7-9 replace all legacy binary .npz snapshots with a run-time 1D radial Chebyshev contour resolvent across 7 nominal poles (Idx 0..6, exact dyadic nodes s_{p,i} converted without rounding to MPFR-192) and 3 spin kinds (Table 2), combined with 1,680-box hypergeometric Green comparisons and Cartan parametrix bounds to certify X_model,core <= 145.1406314528 and PAIR_model,core <= 38.4358297554.

**Plain-English picture:** Handling dT omega is harder because the input omega enters inside a derivative, creating a singular integral near each point. Step 6 first checks that shortest paths of length 1/12000 never loop back around the manifold (the safety radius 1/600 is twenty times bigger) and bounds the local singular part exactly. Near the curved bolt, Steps 7 through 9 solve a clean model on EH_1 x T^3_{150} directly from source across seven radial stations (Table 2) with zero pre-saved tables.

**Do not accidentally conclude:** The seven nominal poles are 0-indexed (Idx 0 through 6) in both Table 2 and code, so 'Pole 6 Kind 0' in the smoke replay refers to the seventh row (nominal pole 29), not the sixth row (nominal pole 12.5).

**Self-check:** Compare the certified injectivity radius r_inj >= 1/600 with the chord scale s = 1/12000. How many chord lengths fit inside one injectivity radius? **Answer:** (1/600) / (1/12000) = 12000 / 600 = 20 chord lengths, ensuring every minimizing geodesic of length <= s is unique and free of conjugate points.

### Lesson 9. Differentiated Inverse Part 2: Field Envelopes, Discrepancy, and Four-Zone Assembly of kappa

**Where to look in the paper:** Section 4.3 (Steps 10-14), Certificate 4.3, Tables 3 and 4, Equation (4.3) (PDF pages 11-13).

**What happens here:** Steps 10-12 bridge the core model back to the real compact manifold M and cover every noncore point with zero archived padding (R9 = 0): Step 11 uses 192/256/640-bit Bessel functions, Nicholson bounds, Voronoi lattice sums, and cancellation-free relative-to-EH collar evaluation to bound |u|_g; Step 10 bounds the compact-to-model discrepancy y_disc = u - u_X (PRICE_CORE <= 30.4903045873, PAIR_EXT_CORE <= 5.8300922859); and Step 12 certifies all six Low, Adjacent, and Far bounds via normal-ball harmonic-replacement staircases. Table 3 sums the four Core contributions cleanly (177.817241202333 point, 50.385231702554 pair). Table 4 compares all four zones covering [1/300, 1/2]: Low attains the point maximum kappa_P = 280.155242865008 and Core attains the pair maximum kappa_H = 50.385231702554. Certificate 4.3 assembles kappa = max(GLOBAL_LOCAL_ID_Q + kappa_P + kappa_H, 39.2557350901) = 82973200152763/250000000000 = 331.892800611052.

**Plain-English picture:** Because the real manifold is finite and glued while the core model runs out to infinity, Step 10 bounds the exact gap between them and Step 12 handles the three outer bands directly with zero padding shortcuts. Putting all four radial bands into Table 4 shows an interesting split: the worst point peak happens just outside the core in the Low band (280.16), while the worst pair slope happens inside the Core band (50.39). Adding those two peaks plus the local prefix 1.35 gives the global bound kappa = 331.892801.

**Do not accidentally conclude:** Do not assume kappa is simply kappa_P + kappa_H (which would miss 1.352326043490), and do not assume the Core zone has the worst point bound; Low sets kappa_P while Core sets kappa_H.

**Self-check:** Add the three terms in Certificate 4.3 by hand: 1.352326043490 + 280.155242865008 + 50.385231702554, and confirm which branch of max(..., 39.2557350901) wins. **Answer:** 1.352326043490 + 280.155242865008 + 50.385231702554 = 331.892800611052, which exceeds 39.2557350901 and equals the exact fraction 82973200152763 / 250000000000.

### Lesson 10. Nonlinear Taylor Remainder and the Exact Rational Banach Gate

**Where to look in the paper:** Section 4.4 (Step 1) and Section 5 (Step 15), Propositions 4.4 and 5.1, Equations (4.4) and (5.1)-(5.4) (PDF pages 12-14).

**What happens here:** The Hodge star map Theta(phi) = *_phi phi is nonlinear in phi. Proposition 4.4 computes the exact 35x35 rational Taylor Gram matrices G^(2) and G^(3) at the flat model, proving |D^2 Theta| <= sqrt(107/9) < c_nl = 3448027/10^6 and, via GL+(7)-naturality on |w|_g <= 1/100, |D^3 Theta| < H3 = 15 (checked in exact Q in Lean 4). Including parallel-transport drift beta = 5997510687/200000000000000 across chords <= s gives exact rational constants a0 and b0 = 75/8 whenever r + s beta <= 1/100. Section 5 collects all eight exact rational operands at r = 1/1250 = 0.0008 and checks three pure-integer inequalities independently in Lean 4, C11/GMP mpq_t, and Python Fraction: (5.2) r + s beta < 1/100; (5.3) self-map margin r - L - (kappa/2)(a0 + b0 r)r^2 > 0.000040750177 > 0; and (5.4) contraction slope kappa(a0 + b0 r)r < 0.917492 < 1 (remaining valid even if H3 is raised past 27.15).

**Plain-English picture:** At this point, every messy 7D geometric bound has been safely rounded outward into eight exact fractions. Closing the fixed-point gate takes only exact integer arithmetic with zero rounding error left anywhere. At radius r = 1/1250, the ball fits inside the nonlinear window, the self-map margin stays strictly positive above 4.075 x 10^-5, and the shrinking slope stays below 0.917492, more than 8.25% below 1.

**Do not accidentally conclude:** Never apply the quadratic remainder bound outside r + s beta <= 1/100; the third-derivative bound H3 = 15 relies on the distortion cap (50/49)^{13/3} valid specifically on |w|_g <= 1/100.

**Self-check:** At r = 1/1250, if a change in Step 12 increased kappa by 12% (from 331.89 to 371.72) while all other operands stayed fixed, what happens to the contraction slope? **Answer:** The slope scales linearly with kappa: 0.917492 x 1.12 = 1.0276 > 1, so strict Banach contraction breaks.

### Lesson 11. Closing the Proof: Fixed Point, C-Infinity Regularity, Stokes Gauge Removal, and Full Holonomy

**Where to look in the paper:** Section 6 (Step 16) and Corollary 1.2 (PDF pages 3-4, 14-15).

**What happens here:** Section 6 completes Theorem 1.1 in three distinct moves. Part 1 applies the Banach fixed-point theorem on the complete closed ball B_r (r = 1/1250) to obtain a unique C^{0,1/2}_inv fixed point w = d eta. Part 2 extends the weak PDE from invariant test forms to all of H^1(M, E) by G_sym-averaging, verifies uniform strong ellipticity because the principal symbol perturbation stays below 0.0028 < 1, and applies Hodge decomposition, difference quotients (H^2_loc), and Schauder bootstrapping to prove eta is C^inf smooth. Part 3 uses Bryant's type-14 torsion identity and Stokes' theorem on d alpha wedge d alpha wedge phi_a (alpha = delta eta) to show 0 >= (3/2)||(d alpha)_14||^2 (1 - r/(sqrt(2)(sqrt(3) - r))). Because the ratio is < 0.000327 < 1, alpha = 0 and d Theta(phi_tilde) = 0 (torsion-free). Finally, Corollary 1.2 proves pi_1(M) = 1 via Joyce conjugacy, Armstrong's theorem, and 12 Seifert-van Kampen surgeries, giving full holonomy Hol(g_{phi_tilde}) = G2.

**Plain-English picture:** Finding the fixed point is only move one of three. Move two proves the solution is infinitely smooth by showing the curved PDE stays strongly elliptic and lifting its regularity step by step. Move three uses Stokes' theorem to kill the extra gauge term we added at the beginning, proving torsion is strictly zero. Finally, showing that every loop on the resolved 7-manifold shrinks to a point guarantees full G2 holonomy rather than a smaller subgroup.

**Do not accidentally conclude:** Banach contraction alone yields neither smoothness nor vanishing torsion, and being torsion-free alone yields only Hol <= G2, not Hol = G2; Parts 2, 3, and Corollary 1.2 are all strictly required.

**Self-check:** Evaluate the Stokes gauge-removal ratio r / (sqrt(2)(sqrt(3) - r)) at r = 1/1250 = 0.0008 and verify it stays below 0.000327. **Answer:** sqrt(3) - 0.0008 = 1.73125; multiplying by sqrt(2) = 1.41421 gives 2.44836; dividing 0.0008 / 2.44836 = 0.00032675 < 0.000327 < 1, keeping the energy factor strictly positive.

### Lesson 12. Four Verification Tracks, Lean 4 Scope, and Trusted Computing Base

**Where to look in the paper:** Section 7, Table 5, and Statements and Declarations (PDF pages 15-16).

**What happens here:** Section 7 lays out the exact four-track clean-room verification design: Track 1 (10 pure Python Fraction modules, ~1.1 min, zero floats, zero external CAS libraries), Track 2 (C11/MPFR-192 for Steps 1-5, ~0.5 min), Track 3 (40 modular C11/MPFR files for Steps 7-14 at 192/256/640-bit precision, receipts = 0, R9 = 0, zero .npz), and Track 4 (Lean 4 v4.35.0, ~0.1 min, zero sorry, zero custom axioms, zero Mathlib, 53/53 exact rational parity with data/*.dat and *.json). One command (bash replay_all.sh, ~7.1 min) runs smoke mode (live-checking Pole 6 Kind 0 and regenerating Steps 1-6 and 10-14 from scratch); bash replay_all.sh --full-step07 (~69 min) deletes and regenerates all 21 Step 7 jobs from scratch. Section 7.1 draws a sharp boundary: Lean 4 proves the rational witness, Joyce conjugacy, van Kampen induction, Banach contraction, gauge removal, and conditional assembly from FixedScaleCertificate, while Tracks 1-3 certify the continuum PDE bounds. Section 7.2 discloses all AI tools used and confirms zero LLMs run inside any verification script.

**Plain-English picture:** Good computer-assisted math tells you plainly what the computer proved, what you still have to trust, and how to rerun every check yourself. All 69 code files stay under 800 lines, build warning-free under both clang and gcc without fast-math, and avoid black-box math packages. Lean 4 locks the exact fractions, topology, fixed point, and gauge removal, while pure Python and MPFR C11 lock the continuum geometry, with zero language models inside any verifier.

**Do not accidentally conclude:** Never claim Lean 4 re-proves the 602-cell MPFR jet cover or the 21 Step 7 resolvent jobs from scratch, and never mistake the 7.1-minute smoke replay for a full cold sweep of all 21 Step 7 jobs.

**Self-check:** What are the five components of the trusted computing base declared in Section 7.1, and which command regenerates all 21 Step 7 jobs from scratch? **Answer:** The five components are (1) CPython exact arbitrary-precision integers, (2) a standards-conforming C11 compiler (checked with clang and gcc), (3) GMP/MPFR, (4) the Lean 4 kernel, and (5) author-checked prose-to-code correspondence. All 21 Step 7 jobs are regenerated from scratch by `bash replay_all.sh --full-step07`.

## Six Core Mechanisms Every Reader Should Master

1. **Zero-trial O(a^4) collar compensation (Sections 1.1, 2.3, 4.1):** Adding a 4D periodic Ewald dipole field of amplitude B_a = a^4/4 = 1/32,400,000,000 across all 48 axes cancels the leading Eguchi-Hanson tail across R = 11/100 to infinite order. Moving from a = 1/250 to a = 1/300 cuts B_a by 625/1296 and keeps global torsion under D0 < 3 x 10^-5, allowing u_tilde = 0 globally with W = 0 and zero mesh seams.
2. **Symmetry-enforced L^2-coercivity split (Section 3):** Splitting the Weitzenbock-Bochner identity at R = 1/20 separates the exact curved cores (63 exact-Q Sturm minors + Hardy supersolutions >= 157.534) from the nearly flat exterior (48-shell harmonic extension >= 76.524 > 76.5). G_sym-invariance eliminates zero-frequency modes on both sides.
3. **Self-consistent scaling-box closure for K (Section 4.2):** Rather than solving Step 5 iteratively, dividing (u, c) by Lambda_box = max(1, sup |Y|_g/K_inf, [Y]_{1/2,s}/K_{1/2}) turns a nonlinear bootstrap into strict regional comparisons (< K_inf and < K_{1/2}) across 97 bolt cells, Kato annulus, and T^7_{1/2} Green exterior, forcing Lambda_box = 1.
4. **Run-time 7-pole core model + zero-padding noncore enclosures for kappa (Section 4.3):** Eliminating every archived .npz table and noncore receipt (R9 = 0), Steps 7-9 solve 1D Chebyshev contour resolvents on EH_1 x T^3_{150} directly at run time across 7 poles x 3 spin kinds, Step 10 bounds the compact-to-model discrepancy y_disc = u - u_X, and Step 12 closes Low/Adjacent/Far directly from Step 2 and Step 11 envelopes to yield kappa = 1.352326 + 280.155243 (Low) + 50.385232 (Core) = 331.892801.
5. **Exact-Q scalar gate separating continuum analysis from Lean 4 assembly (Sections 4.4, 5, 6):** Outward-rounded interval bounds feed eight exact rational operands into Proposition 5.1, where Lean 4 (decide), GMP mpq_t, and Python Fraction independently check r + s beta < 1/100, margin > 0.00004075 > 0, and slope < 0.917492 < 1, feeding Banach contraction, C^inf elliptic bootstrapping, and exact Stokes gauge removal (ratio < 0.000327 < 1).
6. **Topological holonomy lock via Armstrong + 12 surgeries (Section 1.2):** Signing a single coordinate reversal R_rev conjugates the orbifold generators identically to Joyce (1996) eqs (10)-(12). Armstrong's theorem gives pi_1(T^7/Gamma) = 1, and 12 Seifert-van Kampen surgeries replacing C(RP^3) by U_EH keep pi_1(M) = 1 (machine-checked by structural induction in Lean 4), forcing Hol(g_{phi_tilde}) = G2.

## Global Nonclaims (Boundaries That Never Move)

- **NC-NO-CLOSED-FORM.** This proof does not produce a closed-form elementary formula for the torsion-free G2 metric.
- **NC-SINGLE-MANIFOLD-SCALE.** The certificate proves existence only on this single closed Joyce manifold M at the fixed scale a = 1/300, and does not certify other scales or other manifolds.
- **NC-LEAN-TCB-BOUNDARY.** Lean 4 does not re-verify the continuum PDE bounds from first principles; it checks the exact rational witness, topology, Banach contraction, gauge removal, and assembly, while Tracks 1 through 3 in Python and C11 certify the continuum bounds.
- **NC-NO-LLM-IN-VERIFICATION.** No language model runs inside any verification program, and no numerical bound is taken from a language-model output.
- **NC-PENDING-HUMAN-SIGNOFF.** Human author sign-off on the G12 linear read-through, G14 claim review, plain-language audience review, and human transfer assessment remains open prior to public release.

## Locked 12-Item Transfer Assessment, Full Answer Key, and Teach-Back Rubric

Passing bar for human transfer verification: at least 10/12 overall, 4/4 BOUNDARY items, at least 3/4 TRANSFER items, and 4/4 on the one-sentence teach-back rubric.

**T01 (CORE).** What does Theorem 1.1 prove at bolt scale a = 1/300 and chord scale s = 1/12000, and why does Corollary 1.2 conclude full G2 holonomy?

*Answer key:* Theorem 1.1 proves existence of a smooth torsion-free G2 three-form phi_tilde = phi_a + d eta in [phi_a] satisfying N_{1/12000}(phi_tilde - phi_a) <= 1/1250. Corollary 1.2 separately proves pi_1(M) = 1 via Armstrong's theorem and 12 Seifert-van Kampen surgeries, invoking Joyce's holonomy criterion for full holonomy G2.

**T02 (CORE).** Why is W = 0 in Step 4, which radial stratum sets the torsion defect D0, and which region sets the global coercivity floor lambda = 153/2 = 76.5?

*Answer key:* W = 0 because the globally smooth zero trial u_tilde = 0 has zero derivative. The 600-cell transition collar [1/20, 11/100] sets D0 < 3e-5 (cores have exact 0/1, outside < 3.6e-10). The exterior floor 76.524393 > 76.5 sets the bottleneck, since the cores clear 157.534411.

**T03 (CORE).** How are the plain inverse bound K = 13.080532519986 and the differentiated inverse bound kappa = 331.892800611052 assembled from their regional pieces?

*Answer key:* K = K_inf + K_{1/2} = 9.936033468618 + 3.144499051368 via the self-consistent scaling-box argument. kappa = max(GLOBAL_LOCAL_ID_Q + kappa_P + kappa_H, 39.2557350901) = 1.352326043490 + 280.155242865008 (Low) + 50.385231702554 (Core) = 331.892800611052.

**T04 (CORE).** What three strict rational inequalities at r = 1/1250 close Banach contraction, and what two analytic steps are still required in Section 6?

*Answer key:* The three exact checks are r + s beta < 1/100, self-map margin r - L - (kappa/2)(a0 + b0 r)r^2 > 0.000040750177 > 0, and slope kappa(a0 + b0 r)r < 0.917492 < 1. After Part 1 yields a C^{0,1/2} fixed point, Part 2 bootstraps eta to C^inf via strong ellipticity and Schauder estimates, and Part 3 removes the gauge term delta eta via Stokes' theorem.

**T05 (BOUNDARY).** Does this paper produce a closed-form elementary formula for the torsion-free G2 metric, or certify scales other than a = 1/300?

*Answer key:* No. It proves existence only on this single closed Joyce manifold M at the fixed scale a = 1/300, produces no closed-form elementary metric formula, and does not certify other scales or other manifolds.

**T06 (BOUNDARY).** Does Lean 4 re-prove the C11/MPFR continuum PDE bounds from first principles, and what exactly sits inside Lean 4 versus Tracks 1 through 3?

*Answer key:* No. Lean 4 checks the 53 exact rational witnesses, orbifold conjugacy, van Kampen induction, Banach contraction, Stokes gauge removal, and conditional assembly from FixedScaleCertificate; Tracks 1 through 3 in Python Fraction and C11/GMP/MPFR certify the continuum PDE bounds.

**T07 (BOUNDARY).** How do bash replay_all.sh and bash replay_all.sh --full-step07 differ, and does any verification script call a language model?

*Answer key:* bash replay_all.sh (~7.1 min) runs a smoke replay regenerating Steps 1-6 and 10-14 while live-checking Pole 6 Kind 0 against pinned Step 7-9 data; bash replay_all.sh --full-step07 (~69 min) deletes and regenerates all 21 Step 7 pole-kind jobs from scratch. Zero language models run inside any verification program.

**T08 (BOUNDARY).** Why can you NOT apply Q(u, u) >= 76.5 ||u||^2 to an arbitrary non-invariant two-form, or apply H3 = 15 outside r + s beta <= 1/100?

*Answer key:* G_sym-invariance is required to eliminate zero-frequency modes on both the cores and the exterior. The third-derivative bound H3 = 15 uses GL+(7)-naturality specifically inside the distortion ball |w|_g <= 1/100, requiring r + s beta <= 1/100.

**T09 (TRANSFER).** If a revised noncore bound raised kappa by 12 percent (from 331.89 to ~371.72) while keeping a0, b0, D0, K, and r = 1/1250 fixed, does the contraction gate still close?

*Answer key:* No. The contraction slope scales linearly with kappa from 0.917492 to ~1.028 > 1, so strict Banach contraction fails.

**T10 (TRANSFER).** If a modified orbifold had minimum distance 1/5 (= 0.20) between distinct singular axes instead of 1/4, would tubes of radius 0.12 stay disjoint and would R_global = R_home hold on {R_home <= 1/8}?

*Answer key:* No to both. Disjoint tubes of radius 0.12 require axis distance > 0.24 > 0.20, and on {R_home <= 1/8 = 0.125} another axis could lie at distance 0.20 - 0.125 = 0.075 < 0.125, breaking R_global = R_home.

**T11 (TRANSFER).** If someone kept zero trial (u_tilde = 0) at scale a = 1/100 where dipole amplitude a^4/4 is 81 times larger than at a = 1/300, what happens to L = K D0 relative to r = 1/1250?

*Answer key:* Scaling D0 roughly by 81 increases L = K D0 from ~0.000392 to ~0.0318, roughly 40 times larger than r = 0.0008, causing the self-map margin to become strongly negative.

**T12 (TRANSFER).** Suppose another closed G2 fixed-point proof succeeded at witness radius r = 1.1 where r / (sqrt(2)(sqrt(3) - r)) > 1. Which exact step of Section 6 fails?

*Answer key:* Part 3 (Stokes gauge removal) fails because 1 - r/(sqrt(2)(sqrt(3) - r)) turns negative (~ -0.23 < 0), preventing the energy identity from forcing delta eta = 0 (and positivity already requires r < 1/2).

### One-Sentence Teach-Back Rubric (4/4 Required)

- **CLAIM:** States the concrete existence and full-holonomy result at a = 1/300 on Joyce's closed resolution M
- **EVIDENCE:** Names the four-track exact-Q Python, outward-rounded C11/MPFR, and Lean 4 verification basis accurately
- **BOUNDARY:** Preserves the global nonclaims (no closed-form formula, single manifold/scale, Lean vs Tracks 1-3 boundary)
- **TRANSFER:** Explains how changing a parameter (kappa, bolt scale a, axis gap, or radius r) affects the proof

## Complete 60-Passage Reading Index

The companion (`G2_A300_Companion.md` and `G2_A300_Companion.pdf`) breaks the 635-line manuscript into sixty sequential passages (numbered Passage 1 through Passage 60) so you can jump straight to any theorem, table, or proof step:

- **Passage 1.** Abstract overview: the Joyce gluing gap and locking scale a = 1/300 *(Abstract and Front Matter; Lines 68-70; SCOPE)*
- **Passage 2.** Abstract bounds: zero receipts, four certified constants, and Lean 4 scope *(Abstract and Front Matter; Lines 68-70; SCOPE)*
- **Passage 3.** Keywords, subject classifications, and reading map of the paper *(Abstract and Front Matter; Lines 72-84; SCOPE)*
- **Passage 4.** Joyce's gluing construction and twenty-five years of analytic extensions *(Introduction, main results, and proof overview; Lines 86-92; SCOPE)*
- **Passage 5.** Why asymptotic gluing gives no threshold and recent computer-assisted benchmarks *(Introduction, main results, and proof overview; Lines 93-93; SCOPE)*
- **Passage 6.** Three structural features that make the a = 1/300 proof self-contained from source *(Introduction, main results, and proof overview; Lines 95-100; SCOPE)*
- **Passage 7.** The orbifold group Gamma, the 1,024-element symmetry group G_sym, and torsion tau *(Introduction, main results, and proof overview; Lines 102-114; DEFINITION)*
- **Passage 8.** Pointwise exterior norms and the parallel-transported Holder norm N_s *(Introduction, main results, and proof overview; Lines 115-120; DEFINITION)*
- **Passage 9.** Main Existence Theorem: a smooth torsion-free G2 three-form inside radius 1/1250 *(Introduction, main results, and proof overview; Lines 122-140; ANALYTIC)*
- **Passage 10.** Full G2 holonomy via Joyce conjugacy, Armstrong's theorem, and twelve surgeries *(Introduction, main results, and proof overview; Lines 142-158; ANALYTIC)*
- **Passage 11.** Joyce's gauge-fixed nonlinear PDE and its symmetric weak energy form Q(u, v) *(Introduction, main results, and proof overview; Lines 159-171; DEFINITION)*
- **Passage 12.** Two linear inverses, the four continuum bounds, and the 16-step roadmap *(Introduction, main results, and proof overview; Lines 172-180; DEFINITION)*
- **Passage 13.** Counting the 48 singular three-tori and proving tubes of radius 0.12 stay disjoint *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 181-193; ANALYTIC)*
- **Passage 14.** Canonical flat three-form, signed orthogonal chart matrices, and global clearance R(x) *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 195-219; ANALYTIC)*
- **Passage 15.** Quaternion frames and the exact torsion-free Eguchi-Hanson core form *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 221-240; DEFINITION)*
- **Passage 16.** Matching the physical core to the Maurer-Cartan heat model *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 242-245; ANALYTIC)*
- **Passage 17.** Proving smooth core isometry right across the bolt using SO(4) and blow-up charts *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 247-249; ANALYTIC)*
- **Passage 18.** Smooth cutoffs and exact-rational Chebyshev polynomials on the transition collar *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 251-265; DEFINITION)*
- **Passage 19.** The four-dimensional Ewald periodic dipole and the glued collar three-form *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 266-270; DEFINITION)*
- **Passage 20.** Infinite-order smooth joins, exact dipole cancellation, and G_sym-invariance across bolts *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 272-279; ANALYTIC)*
- **Passage 21.** Flat exterior chart norms: distortion k_g, Christoffel symbols, and Riemann curvature *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 281-283; DEFINITION)*
- **Passage 22.** How perturbations of phi control metric distortion, curvature, and torsion *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 285-293; ANALYTIC)*
- **Passage 23.** Proving the metric-map and curvature conversion inequalities from scratch *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 295-297; ANALYTIC)*
- **Passage 24.** Certifying positivity and exterior geometry across 602 contiguous radial cells *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 299-310; ANALYTIC)*
- **Passage 25.** Exact cores, far-region rational positivity, Ewald lattice sums, and order-4 jets *(Orbifold resolution, explicit background three-form phi_a, and metric jets; Lines 311-312; ANALYTIC)*
- **Passage 26.** Converting the linearized G2 operator into the symmetric energy form Q(u, v) *(The gauge-fixed weak operator and global L2-coercivity; Lines 314-324; ANALYTIC)*
- **Passage 27.** Global L2-coercivity theorem: why Q(u, u) stays strictly above 76.5 ||u||^2 *(The gauge-fixed weak operator and global L2-coercivity; Lines 326-336; ANALYTIC)*
- **Passage 28.** Coercivity on the exact cores: 63 Sturm minors, symmetry rules, and Hardy barriers *(The gauge-fixed weak operator and global L2-coercivity; Lines 337-346; ANALYTIC)*
- **Passage 29.** Coercivity on the exterior: harmonic extension across 48 shells and the 76.524 floor *(The gauge-fixed weak operator and global L2-coercivity; Lines 347-358; ANALYTIC)*
- **Passage 30.** Lax-Milgram existence and seven certified energy caps on a lifted half-period cell *(The gauge-fixed weak operator and global L2-coercivity; Lines 360-371; ANALYTIC)*
- **Passage 31.** Choosing the globally smooth zero trial form (W = 0) and certifying defect D0 *(The four continuum bounds of the fixed-point map; Lines 373-389; ANALYTIC)*
- **Passage 32.** Reading Table 1: the four radial strata partitioning M for background torsion *(The four continuum bounds of the fixed-point map; Lines 391-407; ANALYTIC)*
- **Passage 33.** Elliptic regularity for Ac and the self-consistent scaling-box proof trick *(The four continuum bounds of the fixed-point map; Lines 409-412; ANALYTIC)*
- **Passage 34.** Home cylinders, flat-torus Green representation, and Kato annulus barriers in Step 5 *(The four continuum bounds of the fixed-point map; Lines 414-416; ANALYTIC)*
- **Passage 35.** Closing the Step 5 scaling box: 97 bolt cells, pair slopes, and total K = 13.080533 *(The four continuum bounds of the fixed-point map; Lines 416-424; ANALYTIC)*
- **Passage 36.** Schauder regularity for T omega and absorbing the singlet component of omega *(The four continuum bounds of the fixed-point map; Lines 426-429; ANALYTIC)*
- **Passage 37.** Injectivity radius lower bound: why short chords never wrap around M *(The four continuum bounds of the fixed-point map; Lines 431-432; ANALYTIC)*
- **Passage 38.** Local singular integrals in Step 6: contact matrix T_0, flat pair constant, and global prefix *(The four continuum bounds of the fixed-point map; Lines 432-432; ANALYTIC)*
- **Passage 39.** Run-time core model on EH_1 x T^3_{150}: Chebyshev resolvents and 1,680-box continuum comparison *(The four continuum bounds of the fixed-point map; Lines 434-435; ANALYTIC)*
- **Passage 40.** Reading Table 2: all seven pole face ceilings N(rho_i, t_c) across spin kinds *(The four continuum bounds of the fixed-point map; Lines 437-455; ANALYTIC)*
- **Passage 41.** Step 11 undifferentiated field envelopes: high-precision Bessel bounds and Voronoi sums *(The four continuum bounds of the fixed-point map; Lines 457-460; ANALYTIC)*
- **Passage 42.** Step 10 compact-to-model discrepancy: bounding the gap between M and EH_1 x T^3_{150} *(The four continuum bounds of the fixed-point map; Lines 461-461; ANALYTIC)*
- **Passage 43.** Step 12 zero-padding noncore 7D enclosures across Low, Adjacent, and Far zones *(The four continuum bounds of the fixed-point map; Lines 462-463; ANALYTIC)*
- **Passage 44.** Global differentiated inverse assembly: proving kappa = 331.892800611052 *(The four continuum bounds of the fixed-point map; Lines 465-476; ANALYTIC)*
- **Passage 45.** Reading Table 3: exact four-summand core point and pair decomposition *(The four continuum bounds of the fixed-point map; Lines 478-495; ANALYTIC)*
- **Passage 46.** Reading Table 4: the four-zone radial cover of [1/300, 1/2] for kappa *(The four continuum bounds of the fixed-point map; Lines 497-512; ANALYTIC)*
- **Passage 47.** Nonlinear Taylor Gram matrices and the third-derivative cap H3 = 15 *(The four continuum bounds of the fixed-point map; Lines 514-523; ANALYTIC)*
- **Passage 48.** Geodesic torsion drift beta and the quadratic and Lipschitz remainder bounds *(The four continuum bounds of the fixed-point map; Lines 523-533; ANALYTIC)*
- **Passage 49.** Assembling the eight exact rational operands for the Step 15 witness gate *(Exact rational scalar witness (Step 15); Lines 535-547; ANALYTIC)*
- **Passage 50.** The three strict rational Banach inequalities and sensitivity check up to H3 > 27.15 *(Exact rational scalar witness (Step 15); Lines 549-568; ANALYTIC)*
- **Passage 51.** Closing Theorem 1.1 Part 1: Banach contraction on the complete ball B_r *(Fixed point, elliptic regularity, and Stokes gauge removal (Step 16); Lines 570-576; ANALYTIC)*
- **Passage 52.** Closing Theorem 1.1 Part 2: weak PDE extension and C-infinity elliptic bootstrap *(Fixed point, elliptic regularity, and Stokes gauge removal (Step 16); Lines 577-580; ANALYTIC)*
- **Passage 53.** Closing Theorem 1.1 Part 3: exact Stokes gauge removal forcing torsion to zero *(Fixed point, elliptic regularity, and Stokes gauge removal (Step 16); Lines 581-588; ANALYTIC)*
- **Passage 54.** Reproducing every certificate from source: smoke replay versus full cold sweep *(Self-contained verification architecture and disclosures; Lines 590-595; SCOPE)*
- **Passage 55.** Code modularity, AST purity rules, and 53/53 cross-track exact rational parity *(Self-contained verification architecture and disclosures; Lines 595-595; SCOPE)*
- **Passage 56.** Reading Table 5 part 1: Track 1 (exact Q Python) and Track 2 (MPFR-192 Steps 1-5) *(Self-contained verification architecture and disclosures; Lines 597-608; SCOPE)*
- **Passage 57.** Reading Table 5 part 2: Track 3 (MPFR Steps 7-14) and Track 4 (Lean 4 v4.35.0) *(Self-contained verification architecture and disclosures; Lines 609-613; SCOPE)*
- **Passage 58.** Exact Lean 4 formalization boundary and the trusted computing base *(Self-contained verification architecture and disclosures; Lines 615-616; SCOPE)*
- **Passage 59.** Computational methods and generative AI tool-use disclosure *(Self-contained verification architecture and disclosures; Lines 618-620; SCOPE)*
- **Passage 60.** Funding, competing interests, and MIT-licensed data and code availability *(Statements and Declarations; Lines 622-630; SCOPE)*
