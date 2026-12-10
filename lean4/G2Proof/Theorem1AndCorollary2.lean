import G2Proof.ExactWitness
import G2Proof.JoyceTopology
import G2Proof.BanachContraction

/-!
# Conditional Machine-Checked Assembly for Theorem 1 and Corollary 2 at `a = 1/300`

Formalizes the abstract fixed-point, scalar gauge-removal, and conditional assembly
arguments of *"A computer-assisted existence proof for a metric of full G_2 holonomy
on a closed Joyce manifold at a = 1/300"* (Sections 5 and 6).

At `a = 1/300`, `s = 1/12000`, the trial two-form is identically zero (`u_tilde = 0`,
`W_val = 0/1`, zero radial seams or interface regularity premises), and every continuum
operand (`D0_val`, `K_val`, `kappa_val`, `beta_val`, `a0_val`, `b0_val`) is generated
from scratch by the accompanying exact-Q and outward-rounded C11/MPFR-192 certifiers.
-/

namespace G2Proof.Main

open ExactQ Witness Topology OrderedRealField Banach

/-- Explicit typed premises summarizing the continuum PDE, regularity, and
geometric inputs of Sections 2 to 6 at `a = 1/300`, `s = 1/12000`. Every analytic
and geometric theorem from the manuscript and references is exposed transparently
as a field rather than a hidden global axiom. -/
structure FixedScaleCertificate (R : Type) [F : OrderedRealField R] where
  -- Complete normed space of invariant C^{0,1/2} 3-forms equipped with N_s
  Omega3 : CompleteNormedSpace R
  sub_zero_eq : ∀ a b : Omega3.V, Omega3.sub a b = Omega3.zero → a = b
  sub_add_cancel_right : ∀ a b : Omega3.V, Omega3.sub (Omega3.add a b) b = a
  sub_sub_eq : ∀ a b c : Omega3.V,
    Omega3.sub (Omega3.sub a b) (Omega3.sub a c) = Omega3.sub c b
  -- Invariant type-14 2-forms and operators
  Omega2 : Type
  sub2 : Omega2 → Omega2 → Omega2
  normInf2 : Omega2 → R
  d : Omega2 → Omega3.V
  d_sub : ∀ u v : Omega2, d (sub2 u v) = Omega3.sub (d u) (d v)
  -- Linear operators from Section 3 (Lax-Milgram on Q(u,u) >= (153/2) ||u||^2)
  A : Omega2 → Omega2
  T : Omega3.V → Omega2
  L_op : Omega2 → Omega2
  tau : Omega2
  u_tilde : Omega2
  -- Decomposition d(A tau) = d u_tilde + d(A (tau - L_op u_tilde)) (trivially u_tilde = 0)
  dA_decomp : d (A tau) = Omega3.add (d u_tilde) (d (A (sub2 tau (L_op u_tilde))))
  -- Nonlinear remainder *Psi(w)
  star_Psi : Omega3.V → Omega3.V
  -- Linearity of dT on differences
  dT_sub : ∀ x y : Omega3.V,
    Omega3.sub (d (T x)) (d (T y)) = d (T (Omega3.sub x y))
  -- Certified input (i): zero-trial bounds (W = 0, ||tau||_inf <= D_0)
  cert_trial_norm : F.le (Omega3.norm (d u_tilde)) (F.ofQ W_val)
  cert_trial_defect : F.le (normInf2 (sub2 tau (L_op u_tilde))) (F.ofQ D0_val)
  -- Certified input (ii): plain inverse bound N_s(d A c) <= K ||c||_inf
  cert_plain_inverse : ∀ c : Omega2,
    F.le (Omega3.norm (d (A c))) (F.mul (F.ofQ K_val) (normInf2 c))
  -- Certified input (iii): differentiated inverse bound N_s(d T w) <= kappa N_s(w)
  cert_diff_inverse : ∀ w : Omega3.V,
    F.le (Omega3.norm (d (T w))) (F.mul (F.ofQ kappa_val) (Omega3.norm w))
  -- Certified input (iv): nonlinear Taylor bounds on B_r (valid since r + s*beta < 1/100)
  cert_nonlinear_ball :
    F.lt (F.ofQ radius_lhs) (F.ofQ (frac 1 100)) →
    ∀ w : Omega3.V, F.le (Omega3.norm w) (F.ofQ r_val) →
      F.le (Omega3.norm (star_Psi w))
           (F.mul (F.ofQ (ExactQ.div2 nonlinear_coeff)) (F.mul (F.ofQ r_val) (F.ofQ r_val)))
  cert_nonlinear_lip :
    F.lt (F.ofQ radius_lhs) (F.ofQ (frac 1 100)) →
    ∀ w1 w2 : Omega3.V,
      F.le (Omega3.norm w1) (F.ofQ r_val) →
      F.le (Omega3.norm w2) (F.ofQ r_val) →
      F.le (Omega3.norm (Omega3.sub (star_Psi w1) (star_Psi w2)))
           (F.mul (F.mul (F.ofQ nonlinear_coeff) (F.ofQ r_val)) (Omega3.norm (Omega3.sub w1 w2)))
  -- Geometric predicates on 3-forms (phi_a + w) and 2-forms eta
  IsPositive : Omega3.V → Prop
  IsClosed : Omega3.V → Prop
  IsCoclosed : Omega3.V → Prop
  IsSmooth : Omega2 → Prop
  SameCohomologyAsPhiA : Omega3.V → Prop
  HolSubsetG2 : Omega3.V → Prop
  FullHolonomyG2 : Omega3.V → Prop
  -- Positivity ball (r + s*beta < 1/100), closedness (d phi_a = 0), cohomology
  positivity_from_ball : ∀ w : Omega3.V,
    F.le (Omega3.norm w) (F.ofQ r_val) →
    F.lt (F.ofQ radius_lhs) (F.ofQ (frac 1 100)) →
    IsPositive w
  closed_exact_shift : ∀ eta : Omega2, IsClosed (d eta)
  cohomology_exact_shift : ∀ eta : Omega2, SameCohomologyAsPhiA (d eta)
  -- Section 6 elliptic regularity and L^2 quantities for B = -*_{phi_a} d Theta(phi_a + d eta) and u = delta eta
  norm_du14 : Omega2 → R
  norm_du7  : Omega2 → R
  norm_B14  : Omega2 → R
  norm_B7   : Omega2 → R
  ip_B14_du14 : Omega2 → R
  ip_B7_du7   : Omega2 → R
  norm_du14_nonneg : ∀ eta, F.le F.zero (norm_du14 eta)
  norm_du7_nonneg  : ∀ eta, F.le F.zero (norm_du7 eta)
  norm_B14_nonneg  : ∀ eta, F.le F.zero (norm_B14 eta)
  norm_B7_nonneg   : ∀ eta, F.le F.zero (norm_B7 eta)
  regularity_and_gauge_identities :
    ∀ w : Omega3.V,
      F.le (Omega3.norm w) (F.ofQ r_val) →
      w = Omega3.sub (d (A tau)) (d (T (star_Psi w))) →
      let eta := sub2 (A tau) (T (star_Psi w))
      IsSmooth eta ∧
      norm_B14 eta = F.mul (F.ofQ (frac 3 2)) (norm_du14 eta) ∧
      ip_B14_du14 eta = F.mul (F.ofQ (frac 3 2)) (F.mul (norm_du14 eta) (norm_du14 eta)) ∧
      F.add (ip_B14_du14 eta) (ip_B7_du7 eta) = F.zero ∧
      F.le (F.neg (ip_B7_du7 eta)) (F.mul (norm_B7 eta) (norm_du7 eta)) ∧
      F.le (norm_B7 eta)
           (F.mul (OrderedRealField.div (F.ofQ r_val)
                     (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val)))
                  (norm_B14 eta)) ∧
      norm_du14 eta = F.mul (F.sqrt (ofNatR 2)) (norm_du7 eta)
  coclosed_of_B_zero : ∀ eta : Omega2,
    IsSmooth eta → norm_B14 eta = F.zero → norm_B7 eta = F.zero → IsCoclosed (d eta)
  fernandez_gray : ∀ eta : Omega2,
    IsSmooth eta → IsPositive (d eta) → IsClosed (d eta) → IsCoclosed (d eta) →
    HolSubsetG2 (d eta)

/-- Corollary 2 topological and holonomy interface (van Kampen + Joyce Lemma 1.1.3). -/
structure JoyceHolonomyInterface (R : Type) [F : OrderedRealField R]
    (C : FixedScaleCertificate R) where
  G_ext : GroupData
  pi1X : GroupData
  pi1M : GroupData
  B : Fin 12 → GroupData
  iota_ext : (i : Fin 12) → GroupHom (B i) G_ext
  C_fill : Fin 12 → GroupData
  U_fill : Fin 12 → GroupData
  iota_C : (i : Fin 12) → GroupHom (B i) (C_fill i)
  iota_U : (i : Fin 12) → GroupHom (B i) (U_fill i)
  vkX : VanKampenUniversal G_ext pi1X B iota_ext (fun i => Kernel (iota_C i))
  vkM : VanKampenUniversal G_ext pi1M B iota_ext (fun i => Kernel (iota_U i))
  same_boundary_kernel : ∀ (i : Fin 12) (b : (B i).Carrier),
    Kernel (iota_U i) b ↔ Kernel (iota_C i) b
  joyce_orbifold_simply_connected :
    (∀ y, Vec7.eqv (revMap (alpha_orb (revInv y))) (alpha_joyce y)) →
    (∀ y, Vec7.eqv (revMap (beta_orb (revInv y))) (beta_joyce y)) →
    (∀ y, Vec7.eqv (revMap (gamma_orb (revInv y))) (gamma_joyce y)) →
    IsTrivialGroup pi1X
  joyce_lemma_113 : ∀ eta : C.Omega2,
    C.HolSubsetG2 (C.d eta) → IsTrivialGroup pi1M → C.FullHolonomyG2 (C.d eta)

variable {R : Type} [F : OrderedRealField R]

/-- The fixed-point operator `F(w) = d A tau - d T(* Psi(w))` of Section 6. -/
def fixedPointMap (C : FixedScaleCertificate R) (w : C.Omega3.V) : C.Omega3.V :=
  C.Omega3.sub (C.d (C.A C.tau)) (C.d (C.T (C.star_Psi w)))

/-- **Linear step:** `N_s(d A tau) <= L = W + K * D0`. -/
theorem linear_correction_bound (C : FixedScaleCertificate R) :
    F.le (C.Omega3.norm (C.d (C.A C.tau))) (F.ofQ L_val) := by
  rw [C.dA_decomp]
  have htri := C.Omega3.norm_add_le (C.d C.u_tilde) (C.d (C.A (C.sub2 C.tau (C.L_op C.u_tilde))))
  have hplain := C.cert_plain_inverse (C.sub2 C.tau (C.L_op C.u_tilde))
  have hK0 : F.le F.zero (F.ofQ K_val) := by
    rw [← F.ofQ_zero]; exact F.ofQ_le K_nonneg
  have hterm2 := F.le_trans hplain (mul_le_mul_of_nonneg_left C.cert_trial_defect hK0)
  have hsum := add_le_add C.cert_trial_norm hterm2
  have hLeq : F.add (F.ofQ W_val) (F.mul (F.ofQ K_val) (F.ofQ D0_val)) = F.ofQ L_val := by
    unfold L_val
    rw [F.ofQ_add, F.ofQ_mul]
  rw [hLeq] at hsum
  exact F.le_trans htri hsum

/-- **Self-map property:** `F` maps the closed ball `B_r` strictly into `B_r`. -/
theorem F_preserves_ball (C : FixedScaleCertificate R) :
    ∀ w : C.Omega3.V, F.le (C.Omega3.norm w) (F.ofQ r_val) →
      F.le (C.Omega3.norm (fixedPointMap C w)) (F.ofQ r_val) := by
  intro w hw
  unfold fixedPointMap
  have hrad : F.lt (F.ofQ radius_lhs) (F.ofQ (frac 1 100)) := F.ofQ_lt radius_strict_lt
  have htri := C.Omega3.norm_triangle_sub (C.d (C.A C.tau)) C.Omega3.zero (C.d (C.T (C.star_Psi w)))
  rw [C.Omega3.sub_zero, C.Omega3.norm_sub_symm C.Omega3.zero, C.Omega3.sub_zero] at htri
  have h1 := linear_correction_bound C
  have h2_diff := C.cert_diff_inverse (C.star_Psi w)
  have h2_nl := C.cert_nonlinear_ball hrad w hw
  have hkap0 : F.le F.zero (F.ofQ kappa_val) := by
    rw [← F.ofQ_zero]; exact le_of_lt (F.ofQ_lt kappa_pos)
  have h2 := F.le_trans h2_diff (mul_le_mul_of_nonneg_left h2_nl hkap0)
  have h2_eq :
      F.mul (F.ofQ kappa_val) (F.mul (F.ofQ (ExactQ.div2 nonlinear_coeff)) (F.mul (F.ofQ r_val) (F.ofQ r_val)))
      = F.ofQ (ExactQ.div2 kappa_val * nonlinear_coeff * ExactQ.sq r_val) := by
    have hr_sq : F.ofQ (R := R) (ExactQ.sq r_val) = F.mul (F.ofQ r_val) (F.ofQ r_val) :=
      F.ofQ_mul r_val r_val
    rw [F.ofQ_mul, F.ofQ_mul, hr_sq]
    have hq_comm : kappa_val * ExactQ.div2 nonlinear_coeff ≈q ExactQ.div2 kappa_val * nonlinear_coeff := by
      decide
    rw [← F.mul_assoc, ← F.ofQ_mul, F.ofQ_eqv hq_comm, F.ofQ_mul]
  rw [h2_eq] at h2
  have hsum := add_le_add h1 h2
  rw [← F.ofQ_add] at hsum
  have hself : F.le (F.ofQ selfmap_rhs) (F.ofQ r_val) := le_of_lt (F.ofQ_lt selfmap_strict)
  exact F.le_trans (F.le_trans htri hsum) hself

/-- **Strict contraction on `B_r`:** Lipschitz constant is `q = kappa * (a0 + b0 * r) * r < 1`. -/
theorem F_is_contraction (C : FixedScaleCertificate R) :
    ∀ w1 w2 : C.Omega3.V,
      F.le (C.Omega3.norm w1) (F.ofQ r_val) →
      F.le (C.Omega3.norm w2) (F.ofQ r_val) →
      F.le (C.Omega3.norm (C.Omega3.sub (fixedPointMap C w1) (fixedPointMap C w2)))
           (F.mul (F.ofQ contraction_slope) (C.Omega3.norm (C.Omega3.sub w1 w2))) := by
  intro w1 w2 hw1 hw2
  unfold fixedPointMap
  rw [C.sub_sub_eq, C.dT_sub, C.Omega3.norm_sub_symm]
  have h1 := C.cert_diff_inverse (C.Omega3.sub (C.star_Psi w2) (C.star_Psi w1))
  rw [C.Omega3.norm_sub_symm (C.star_Psi w2) (C.star_Psi w1)] at h1
  have hrad : F.lt (F.ofQ radius_lhs) (F.ofQ (frac 1 100)) := F.ofQ_lt radius_strict_lt
  have h2 := C.cert_nonlinear_lip hrad w1 w2 hw1 hw2
  have hkap0 : F.le F.zero (F.ofQ kappa_val) := by
    rw [← F.ofQ_zero]; exact F.ofQ_le (by decide)
  have h3 := F.le_trans h1 (mul_le_mul_of_nonneg_left h2 hkap0)
  rw [← F.mul_assoc, ← F.mul_assoc] at h3
  have hslope_eq : F.mul (F.ofQ kappa_val) (F.mul (F.ofQ nonlinear_coeff) (F.ofQ r_val))
                 = F.ofQ contraction_slope := by
    unfold contraction_slope
    rw [F.ofQ_mul, F.ofQ_mul, F.mul_assoc]
  rw [F.mul_assoc (F.ofQ kappa_val) (F.ofQ nonlinear_coeff) (F.ofQ r_val), hslope_eq] at h3
  rw [C.Omega3.norm_sub_symm w2 w1]
  exact h3

/-- **Section 6 Gauge-Removal Factor Positivity (machine-checked from exact Q):**
In any `OrderedRealField R`, `sqrt(3) > r` and `1 - r / (sqrt(2) * (sqrt(3) - r)) > 0`. -/
theorem gauge_factor_pos :
    let sqrt2 : R := F.sqrt (ofNatR 2)
    let sqrt3 : R := F.sqrt (ofNatR 3)
    F.lt (F.ofQ r_val) sqrt3 ∧
    F.lt F.zero (OrderedRealField.sub F.one
      (OrderedRealField.div (F.ofQ r_val)
        (F.mul sqrt2 (OrderedRealField.sub sqrt3 (F.ofQ r_val))))) := by
  have hq3_pos : F.le F.zero (F.ofQ q3_lower) := by
    rw [← F.ofQ_zero]; exact le_of_lt (F.ofQ_lt q3_lower_pos)
  have hq2_pos : F.le F.zero (F.ofQ q2_lower) := by
    rw [← F.ofQ_zero]; exact le_of_lt (F.ofQ_lt q2_lower_pos)
  have h3_nonneg : F.le F.zero (ofNatR (R := R) 3) := ofNatR_nonneg 3
  have h2_nonneg : F.le F.zero (ofNatR (R := R) 2) := ofNatR_nonneg 2
  have hq3_sq : F.lt (F.mul (F.ofQ q3_lower) (F.ofQ q3_lower)) (ofNatR 3) := by
    rw [← F.ofQ_mul]; exact F.ofQ_lt q3_sq_lt_3
  have hq2_sq : F.lt (F.mul (F.ofQ q2_lower) (F.ofQ q2_lower)) (ofNatR 2) := by
    rw [← F.ofQ_mul]; exact F.ofQ_lt q2_sq_lt_2
  have hq3_lt_s3 : F.lt (F.ofQ q3_lower) (F.sqrt (ofNatR 3)) :=
    lt_sqrt_of_sq_lt hq3_pos h3_nonneg hq3_sq
  have hq2_lt_s2 : F.lt (F.ofQ q2_lower) (F.sqrt (ofNatR 2)) :=
    lt_sqrt_of_sq_lt hq2_pos h2_nonneg hq2_sq
  have hr_lt_q3 : F.lt (F.ofQ r_val) (F.ofQ q3_lower) := F.ofQ_lt r_lt_q3
  have hr_lt_s3 : F.lt (F.ofQ r_val) (F.sqrt (ofNatR 3)) := lt_trans hr_lt_q3 hq3_lt_s3
  refine ⟨hr_lt_s3, ?_⟩
  have hdiff_lt : F.lt (OrderedRealField.sub (F.ofQ q3_lower) (F.ofQ r_val))
                       (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val)) :=
    add_lt_add_right hq3_lt_s3 (F.neg (F.ofQ r_val))
  have hdiff_q_pos : F.lt F.zero (OrderedRealField.sub (F.ofQ q3_lower) (F.ofQ r_val)) :=
    sub_pos_of_lt hr_lt_q3
  have hs2_pos : F.lt F.zero (F.sqrt (ofNatR 2)) :=
    lt_of_le_of_lt hq2_pos hq2_lt_s2
  have hprod_lt :
      F.lt (F.mul (F.ofQ q2_lower) (OrderedRealField.sub (F.ofQ q3_lower) (F.ofQ r_val)))
           (F.mul (F.sqrt (ofNatR 2)) (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val))) :=
    lt_trans (mul_lt_mul_of_pos_right hq2_lt_s2 hdiff_q_pos)
             (mul_lt_mul_of_pos_left hdiff_lt hs2_pos)
  have hr_lt_prod_q :
      F.lt (F.ofQ r_val) (F.mul (F.ofQ q2_lower) (OrderedRealField.sub (F.ofQ q3_lower) (F.ofQ r_val))) := by
    have h := F.ofQ_lt gauge_rational_strict
    have hsub_eq : F.ofQ (q3_lower - r_val) = OrderedRealField.sub (F.ofQ q3_lower) (F.ofQ r_val) := by
      change F.ofQ (q3_lower + (-r_val)) = _
      rw [F.ofQ_add, F.ofQ_neg]
      rfl
    rw [F.ofQ_mul, hsub_eq] at h
    exact h
  have hr_lt_den :
      F.lt (F.ofQ r_val)
           (F.mul (F.sqrt (ofNatR 2)) (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val))) :=
    lt_trans hr_lt_prod_q hprod_lt
  have hden_pos :
      F.lt F.zero (F.mul (F.sqrt (ofNatR 2)) (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val))) :=
    mul_pos hs2_pos (sub_pos_of_lt hr_lt_s3)
  have hdiv_lt_one :
      F.lt (OrderedRealField.div (F.ofQ r_val)
              (F.mul (F.sqrt (ofNatR 2)) (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val))))
           F.one := by
    have h1 := mul_lt_mul_of_pos_right hr_lt_den (inv_pos hden_pos)
    rw [F.mul_inv_cancel _ (ne_of_gt hden_pos)] at h1
    exact h1
  exact sub_pos_of_lt hdiv_lt_one

/-- **Section 6 Gauge Removal (machine-checked algebraic proof):**
From the smooth fixed-point identities of Section 6, proves `norm_B14 eta = 0` and
`norm_B7 eta = 0`, hence `d Theta(phi_a + d eta) = 0`. -/
theorem section6_gauge_removal (C : FixedScaleCertificate R)
    (w : C.Omega3.V)
    (hw_ball : F.le (C.Omega3.norm w) (F.ofQ r_val))
    (hw_fix : w = fixedPointMap C w) :
    let eta := C.sub2 (C.A C.tau) (C.T (C.star_Psi w))
    C.IsSmooth eta ∧ C.norm_B14 eta = F.zero ∧ C.norm_B7 eta = F.zero := by
  rcases C.regularity_and_gauge_identities w hw_ball hw_fix with
    ⟨hsmooth, hB14_eq, hip14_eq, hpair0, hCS, hB7_le, hstokes⟩
  dsimp only at hsmooth hB14_eq hip14_eq hpair0 hCS hB7_le hstokes ⊢
  let eta := C.sub2 (C.A C.tau) (C.T (C.star_Psi w))
  have hs2_pos : F.lt F.zero (F.sqrt (ofNatR (R := R) 2)) := by
    have hq2_pos : F.le F.zero (F.ofQ (R := R) q2_lower) := by
      rw [← F.ofQ_zero]; exact le_of_lt (F.ofQ_lt q2_lower_pos)
    have hq2_lt : F.lt (F.ofQ (R := R) q2_lower) (F.sqrt (ofNatR 2)) :=
      lt_sqrt_of_sq_lt hq2_pos (ofNatR_nonneg 2) (by rw [← F.ofQ_mul]; exact F.ofQ_lt q2_sq_lt_2)
    exact lt_of_le_of_lt hq2_pos hq2_lt
  rcases gauge_factor_pos (R := R) with ⟨hr_lt_s3, hfac_pos⟩
  have hip14_le : F.le (C.ip_B14_du14 eta) (F.mul (C.norm_B7 eta) (C.norm_du7 eta)) := by
    have h1 : C.ip_B14_du14 eta = F.neg (C.ip_B7_du7 eta) := by
      symm
      apply neg_eq_of_add_eq_zero
      rw [F.add_comm]
      exact hpair0
    rw [h1]
    exact hCS
  have hdu7_eq : C.norm_du7 eta = OrderedRealField.div (C.norm_du14 eta) (F.sqrt (ofNatR 2)) := by
    have h := congrArg (F.mul (F.inv (F.sqrt (ofNatR 2)))) hstokes
    rw [← F.mul_assoc, inv_mul_cancel (ne_of_gt hs2_pos), F.one_mul] at h
    rw [F.mul_comm] at h
    exact h.symm
  let c_ratio : R :=
    OrderedRealField.div (F.ofQ r_val)
      (F.mul (F.sqrt (ofNatR 2)) (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val)))
  have hrhs_le :
      F.le (F.mul (C.norm_B7 eta) (C.norm_du7 eta))
           (F.mul (F.mul (F.ofQ (frac 3 2)) (F.mul (C.norm_du14 eta) (C.norm_du14 eta))) c_ratio) := by
    have h1 := mul_le_mul_of_nonneg_right hB7_le (C.norm_du7_nonneg eta)
    rw [hB14_eq, hdu7_eq] at h1
    have h_alg :
        F.mul (F.mul (OrderedRealField.div (F.ofQ r_val)
                        (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val)))
                     (F.mul (F.ofQ (frac 3 2)) (C.norm_du14 eta)))
              (OrderedRealField.div (C.norm_du14 eta) (F.sqrt (ofNatR 2)))
        = F.mul (F.mul (F.ofQ (frac 3 2)) (F.mul (C.norm_du14 eta) (C.norm_du14 eta))) c_ratio := by
      unfold c_ratio OrderedRealField.div
      have hs3_sub_pos := sub_pos_of_lt hr_lt_s3
      have hinv_mul :
          F.inv (F.mul (F.sqrt (ofNatR 2)) (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val)))
          = F.mul (F.inv (F.sqrt (ofNatR 2)))
                  (F.inv (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val))) := by
        have hprod_ne := ne_of_gt (mul_pos hs2_pos hs3_sub_pos)
        have hcheck :
            F.mul (F.mul (F.sqrt (ofNatR 2)) (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val)))
                  (F.mul (F.inv (F.sqrt (ofNatR 2)))
                         (F.inv (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val)))) = F.one := by
          calc
            F.mul (F.mul (F.sqrt (ofNatR 2)) (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val)))
                  (F.mul (F.inv (F.sqrt (ofNatR 2)))
                         (F.inv (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val))))
                = F.mul (F.mul (F.sqrt (ofNatR 2)) (F.inv (F.sqrt (ofNatR 2))))
                        (F.mul (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val))
                               (F.inv (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val)))) := by
                  rw [F.mul_assoc, F.mul_assoc]
                  congr 1
                  rw [← F.mul_assoc, F.mul_comm (OrderedRealField.sub _ _) (F.inv (F.sqrt (ofNatR 2))), F.mul_assoc]
            _ = F.mul F.one F.one := by
                  rw [F.mul_inv_cancel _ (ne_of_gt hs2_pos), F.mul_inv_cancel _ (ne_of_gt hs3_sub_pos)]
            _ = F.one := F.one_mul F.one
        have h2 := congrArg (F.mul (F.inv (F.mul (F.sqrt (ofNatR 2)) (OrderedRealField.sub (F.sqrt (ofNatR 3)) (F.ofQ r_val))))) hcheck
        rw [← F.mul_assoc, inv_mul_cancel hprod_ne, F.one_mul, mul_one] at h2
        exact h2.symm
      rw [hinv_mul]
      let a := F.ofQ (R := R) r_val
      let b := F.inv (OrderedRealField.sub (F.sqrt (ofNatR (R := R) 3)) (F.ofQ r_val))
      let c := F.ofQ (R := R) (frac 3 2)
      let d := C.norm_du14 eta
      let e := F.inv (F.sqrt (ofNatR (R := R) 2))
      change F.mul (F.mul (F.mul a b) (F.mul c d)) (F.mul d e) = F.mul (F.mul c (F.mul d d)) (F.mul a (F.mul e b))
      calc
        F.mul (F.mul (F.mul a b) (F.mul c d)) (F.mul d e)
            = F.mul (F.mul (F.mul c d) (F.mul d e)) (F.mul a b) := by
              rw [F.mul_comm (F.mul a b) (F.mul c d), F.mul_assoc (F.mul c d) (F.mul a b),
                  F.mul_comm (F.mul a b) (F.mul d e), ← F.mul_assoc (F.mul c d) (F.mul d e)]
        _ = F.mul (F.mul (F.mul c (F.mul d d)) e) (F.mul a b) := by
              rw [← F.mul_assoc (F.mul c d) d e, F.mul_assoc c d d]
        _ = F.mul (F.mul c (F.mul d d)) (F.mul a (F.mul e b)) := by
              rw [F.mul_assoc (F.mul c (F.mul d d)) e (F.mul a b),
                  ← F.mul_assoc e a b, F.mul_comm e a, F.mul_assoc a e b]
    rw [h_alg] at h1
    rw [hdu7_eq]
    exact h1
  have hmain :
      F.le (F.mul (F.mul (F.ofQ (frac 3 2)) (F.mul (C.norm_du14 eta) (C.norm_du14 eta)))
                  (OrderedRealField.sub F.one c_ratio))
           F.zero := by
    have hcomb := F.le_trans hip14_le hrhs_le
    rw [hip14_eq] at hcomb
    rw [mul_sub, mul_one]
    have hsub := sub_le_sub_right hcomb
      (F.mul (F.mul (F.ofQ (frac 3 2)) (F.mul (C.norm_du14 eta) (C.norm_du14 eta))) c_ratio)
    rw [OrderedRealField.sub_self] at hsub
    exact hsub
  have h32_pos : F.lt F.zero (F.ofQ (R := R) (frac 3 2)) := by
    rw [← F.ofQ_zero]; exact F.ofQ_lt (by decide)
  have hsq_le0 : F.le (F.mul (C.norm_du14 eta) (C.norm_du14 eta)) F.zero := by
    have h1 : F.le (F.mul (F.ofQ (frac 3 2)) (F.mul (C.norm_du14 eta) (C.norm_du14 eta))) F.zero :=
      le_of_mul_le_mul_left (c := OrderedRealField.sub F.one c_ratio)
        (by rw [F.mul_comm, mul_zero]; exact hmain) hfac_pos
    exact le_of_mul_le_mul_left (c := F.ofQ (frac 3 2)) (by rw [mul_zero]; exact h1) h32_pos
  have hdu14_zero : C.norm_du14 eta = F.zero := by
    apply F.le_antisymm _ (C.norm_du14_nonneg eta)
    apply Classical.byContradiction
    intro hnot
    have hpos : F.lt F.zero (C.norm_du14 eta) := lt_of_not_le hnot
    exact not_le_of_lt (mul_pos hpos hpos) hsq_le0
  have hB14_zero : C.norm_B14 eta = F.zero := by
    rw [hB14_eq, hdu14_zero, mul_zero]
  have hB7_zero : C.norm_B7 eta = F.zero := by
    rw [hB14_zero, mul_zero] at hB7_le
    exact F.le_antisymm hB7_le (C.norm_B7_nonneg eta)
  exact ⟨hsmooth, hB14_zero, hB7_zero⟩

/-- **THEOREM 1 (Conditional Machine-Checked Assembly of Torsion-Free `G_2` Existence at `a = 1/300`):**
Given `(C : FixedScaleCertificate R)`, there exists a smooth invariant type-14 2-form `eta`
such that `phi_a + d eta` is positive, closed, coclosed, represents `[phi_a]`, satisfies
`N_{1/12000}(d eta) <= 1/1250`, and has `Hol(g_{phi_a + d eta}) subset G_2`. -/
theorem theorem1_torsion_free_G2 (C : FixedScaleCertificate R) :
    ∃ eta : C.Omega2,
      C.IsSmooth eta ∧
      F.le (C.Omega3.norm (C.d eta)) (F.ofQ r_val) ∧
      C.IsPositive (C.d eta) ∧
      C.IsClosed (C.d eta) ∧
      C.IsCoclosed (C.d eta) ∧
      C.SameCohomologyAsPhiA (C.d eta) ∧
      C.HolSubsetG2 (C.d eta) := by
  have hr0 : F.le F.zero (F.ofQ (R := R) r_val) := by
    rw [← F.ofQ_zero]; exact le_of_lt (F.ofQ_lt r_pos)
  have hq0 : F.le F.zero (F.ofQ (R := R) contraction_slope) := by
    rw [← F.ofQ_zero]; exact F.ofQ_le slope_nonneg
  have hq1 : F.lt (F.ofQ (R := R) contraction_slope) F.one := by
    rw [← F.ofQ_one]; exact F.ofQ_lt slope_strict_lt_one
  rcases exists_unique_fixed_point_closed_ball
      C.Omega3 C.sub_zero_eq (fixedPointMap C) (F.ofQ r_val) (F.ofQ contraction_slope)
      hr0 hq0 hq1 (F_preserves_ball C) (F_is_contraction C) with
    ⟨w, hw_ball, hw_fix, _⟩
  let eta : C.Omega2 := C.sub2 (C.A C.tau) (C.T (C.star_Psi w))
  have hd_eta : C.d eta = w := by
    change C.d (C.sub2 (C.A C.tau) (C.T (C.star_Psi w))) = w
    rw [C.d_sub]
    exact hw_fix
  have hnorm : F.le (C.Omega3.norm (C.d eta)) (F.ofQ r_val) := by
    rw [hd_eta]; exact hw_ball
  have hrad : F.lt (F.ofQ (R := R) radius_lhs) (F.ofQ (frac 1 100)) :=
    F.ofQ_lt radius_strict_lt
  have hpos : C.IsPositive (C.d eta) := C.positivity_from_ball (C.d eta) hnorm hrad
  have hclosed : C.IsClosed (C.d eta) := C.closed_exact_shift eta
  have hcohom : C.SameCohomologyAsPhiA (C.d eta) := C.cohomology_exact_shift eta
  rcases section6_gauge_removal C w hw_ball hw_fix.symm with ⟨hsmooth, hB14_0, hB7_0⟩
  have hcoclosed : C.IsCoclosed (C.d eta) := C.coclosed_of_B_zero eta hsmooth hB14_0 hB7_0
  have hhol : C.HolSubsetG2 (C.d eta) := C.fernandez_gray eta hsmooth hpos hclosed hcoclosed
  exact ⟨eta, hsmooth, hnorm, hpos, hclosed, hcoclosed, hcohom, hhol⟩

/-- **COROLLARY 2 (Conditional Machine-Checked Assembly of Full `G_2` Holonomy at `a = 1/300`):**
Given `(C : FixedScaleCertificate R)` and `(J : JoyceHolonomyInterface R C)`, the torsion-free
structure of Theorem 1 satisfies `FullHolonomyG2 (C.d eta)`. -/
theorem corollary2_full_G2_holonomy (C : FixedScaleCertificate R) (J : JoyceHolonomyInterface R C) :
    ∃ eta : C.Omega2,
      C.IsSmooth eta ∧
      F.le (C.Omega3.norm (C.d eta)) (F.ofQ r_val) ∧
      C.FullHolonomyG2 (C.d eta) := by
  rcases theorem1_torsion_free_G2 C with ⟨eta, hsmooth, hnorm, _, _, _, _, hhol⟩
  have hpi1X : IsTrivialGroup J.pi1X :=
    J.joyce_orbifold_simply_connected conj_alpha_eq_joyce conj_beta_eq_joyce conj_gamma_eq_joyce
  have hpi1M : IsTrivialGroup J.pi1M :=
    van_kampen_surgery_simply_connected J.vkX J.vkM J.same_boundary_kernel hpi1X
  exact ⟨eta, hsmooth, hnorm, J.joyce_lemma_113 eta hhol hpi1M⟩

end G2Proof.Main
