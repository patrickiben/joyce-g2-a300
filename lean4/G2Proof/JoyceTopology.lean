import G2Proof.ExactRat

/-!
# Joyce Orbifold Conjugation and Abstract Van Kampen Reduction (`JoyceTopology`)

1. Proves identically in exact rational coordinates that the signed coordinate reversal
   `R(x1,...,x7) = (x7, x6, x5, x4, x3, x2, -x1)` conjugates the three orbifold
   involutions `alpha_orb, beta_orb, gamma_orb` of Section 2 to
   Joyce (1996) equations (10) to (12).
2. Verifies the rational tube-radius inequality `(2 * 12/100)^2 < 1/16` (the 48-axis
   enumeration proving minimum squared separation `1/16` is checked in
   `step01_03_exact/test_topology_and_bolt_exact.py`).
3. Formalizes the abstract universal-property van Kampen pushout reduction: given two
   pushouts sharing the same exterior and boundary maps inducing the same quotient
   kernel, trivial fundamental group transfers across the 12 surgeries.
-/

namespace G2Proof.Topology

open ExactQ

/-- A 7-tuple of rational coordinates representing a point in `(Q/Z)^7` (lifted to `Q^7`). -/
structure Vec7 where
  x1 : ExactQ
  x2 : ExactQ
  x3 : ExactQ
  x4 : ExactQ
  x5 : ExactQ
  x6 : ExactQ
  x7 : ExactQ

def Vec7.eqv (u v : Vec7) : Prop :=
  u.x1 ≈q v.x1 ∧ u.x2 ≈q v.x2 ∧ u.x3 ≈q v.x3 ∧ u.x4 ≈q v.x4 ∧
  u.x5 ≈q v.x5 ∧ u.x6 ≈q v.x6 ∧ u.x7 ≈q v.x7

def half : ExactQ := frac 1 2

-- Generators of Gamma in Section 2
def alpha_orb (x : Vec7) : Vec7 :=
  ⟨x.x1, x.x2, x.x3, -x.x4, -x.x5, -x.x6, -x.x7⟩

def beta_orb (x : Vec7) : Vec7 :=
  ⟨x.x1, -x.x2, -x.x3, x.x4, x.x5, half - x.x6, -x.x7⟩

def gamma_orb (x : Vec7) : Vec7 :=
  ⟨-x.x1, x.x2, -x.x3, x.x4, half - x.x5, x.x6, half - x.x7⟩

-- Joyce (1996) Part I, Section 2.1, equations (10) to (12)
def alpha_joyce (y : Vec7) : Vec7 :=
  ⟨-y.x1, -y.x2, -y.x3, -y.x4, y.x5, y.x6, y.x7⟩

def beta_joyce (y : Vec7) : Vec7 :=
  ⟨-y.x1, half - y.x2, y.x3, y.x4, -y.x5, -y.x6, y.x7⟩

def gamma_joyce (y : Vec7) : Vec7 :=
  ⟨half - y.x1, y.x2, half - y.x3, y.x4, -y.x5, y.x6, -y.x7⟩

-- Signed coordinate reversal R and its exact inverse R_inv (Corollary 1.2)
def revMap (x : Vec7) : Vec7 :=
  ⟨x.x7, x.x6, x.x5, x.x4, x.x3, x.x2, -x.x1⟩

def revInv (y : Vec7) : Vec7 :=
  ⟨-y.x7, y.x6, y.x5, y.x4, y.x3, y.x2, y.x1⟩

private theorem neg_neg_eqv (q : ExactQ) : -(-q) ≈q q := by
  change (-(-q.num)) * (q.den : Int) = q.num * (q.den : Int)
  rw [Int.neg_neg]

theorem revMap_revInv (y : Vec7) : Vec7.eqv (revMap (revInv y)) y := by
  refine ⟨ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _,
          ExactQ.eqv_refl _, ExactQ.eqv_refl _, neg_neg_eqv _⟩

theorem revInv_revMap (x : Vec7) : Vec7.eqv (revInv (revMap x)) x := by
  refine ⟨neg_neg_eqv _, ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _,
          ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _⟩

/-- Exact conjugation of `alpha_orb` to Joyce (10). -/
theorem conj_alpha_eq_joyce (y : Vec7) :
    Vec7.eqv (revMap (alpha_orb (revInv y))) (alpha_joyce y) := by
  refine ⟨ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _,
          ExactQ.eqv_refl _, ExactQ.eqv_refl _, neg_neg_eqv _⟩

/-- Exact conjugation of `beta_orb` to Joyce (11). -/
theorem conj_beta_eq_joyce (y : Vec7) :
    Vec7.eqv (revMap (beta_orb (revInv y))) (beta_joyce y) := by
  refine ⟨ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _,
          ExactQ.eqv_refl _, ExactQ.eqv_refl _, neg_neg_eqv _⟩

/-- Exact conjugation of `gamma_orb` to Joyce (12). -/
theorem conj_gamma_eq_joyce (y : Vec7) :
    Vec7.eqv (revMap (gamma_orb (revInv y))) (gamma_joyce y) := by
  refine ⟨ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _, ExactQ.eqv_refl _,
          ExactQ.eqv_refl _, ExactQ.eqv_refl _, ?_⟩
  change (-(-(-y.x7.num))) * (y.x7.den : Int) = (-y.x7.num) * (y.x7.den : Int)
  rw [Int.neg_neg]

/-- Exact rational comparison verifying pairwise axis separation `1/4 > 2 * 0.12`. -/
theorem axis_tube_disjointness :
    ExactQ.sq (ExactQ.ofNat 2 * frac 12 100) <q frac 1 16 := by decide

/-- Minimal group structure sufficient to state van Kampen universal properties cleanly. -/
structure GroupData where
  Carrier : Type
  one : Carrier
  mul : Carrier → Carrier → Carrier
  inv : Carrier → Carrier

/-- Group homomorphism preserving identity and multiplication. -/
structure GroupHom (G H : GroupData) where
  toFun : G.Carrier → H.Carrier
  map_one : toFun G.one = H.one
  map_mul : ∀ a b, toFun (G.mul a b) = H.mul (toFun a) (toFun b)

/-- Triviality of a group: every element equals the identity. -/
def IsTrivialGroup (G : GroupData) : Prop :=
  ∀ g : G.Carrier, g = G.one

/-- Kernel of a group homomorphism. -/
def Kernel {G H : GroupData} (f : GroupHom G H) (g : G.Carrier) : Prop :=
  f.toFun g = H.one

/-- Universal property of the van Kampen pushout of `G_ext` killing the images of
the 12 boundary kernels `K_i`. -/
structure VanKampenUniversal (G_ext Q : GroupData)
    (B : Fin 12 → GroupData)
    (iota_ext : (i : Fin 12) → GroupHom (B i) G_ext)
    (K : (i : Fin 12) → (B i).Carrier → Prop) where
  quot : GroupHom G_ext Q
  kills : ∀ (i : Fin 12) (b : (B i).Carrier), K i b → quot.toFun ((iota_ext i).toFun b) = Q.one
  desc : ∀ (H : GroupData) (φ : GroupHom G_ext H),
    (∀ (i : Fin 12) (b : (B i).Carrier), K i b → φ.toFun ((iota_ext i).toFun b) = H.one) →
    GroupHom Q H
  desc_comp : ∀ (H : GroupData) (φ : GroupHom G_ext H)
    (hφ : ∀ (i : Fin 12) (b : (B i).Carrier), K i b → φ.toFun ((iota_ext i).toFun b) = H.one)
    (x : G_ext.Carrier),
    (desc H φ hφ).toFun (quot.toFun x) = φ.toFun x
  uniq : ∀ (H : GroupData) (ψ₁ ψ₂ : GroupHom Q H),
    (∀ x : G_ext.Carrier, ψ₁.toFun (quot.toFun x) = ψ₂.toFun (quot.toFun x)) →
    ∀ q : Q.Carrier, ψ₁.toFun q = ψ₂.toFun q

/-- **Surgery Simple-Connectivity Theorem (Corollary 1.2 van Kampen step):**
If `pi_1(X)` is trivial, and the 12 Eguchi-Hanson fillings induce boundary homomorphisms
with the exact same kernels as the 12 orbifold cones, then `pi_1(M)` is trivial. -/
theorem van_kampen_surgery_simply_connected
    {G_ext pi1X pi1M : GroupData}
    {B : Fin 12 → GroupData}
    {iota_ext : (i : Fin 12) → GroupHom (B i) G_ext}
    {C_fill U_fill : Fin 12 → GroupData}
    {iota_C : (i : Fin 12) → GroupHom (B i) (C_fill i)}
    {iota_U : (i : Fin 12) → GroupHom (B i) (U_fill i)}
    (vkX : VanKampenUniversal G_ext pi1X B iota_ext (fun i => Kernel (iota_C i)))
    (vkM : VanKampenUniversal G_ext pi1M B iota_ext (fun i => Kernel (iota_U i)))
    (h_same_ker : ∀ (i : Fin 12) (b : (B i).Carrier),
      Kernel (iota_U i) b ↔ Kernel (iota_C i) b)
    (hX_triv : IsTrivialGroup pi1X) :
    IsTrivialGroup pi1M := by
  have hM_kills_C : ∀ (i : Fin 12) (b : (B i).Carrier),
      Kernel (iota_C i) b → vkM.quot.toFun ((iota_ext i).toFun b) = pi1M.one := by
    intro i b hb
    exact vkM.kills i b ((h_same_ker i b).mpr hb)
  have hX_kills_U : ∀ (i : Fin 12) (b : (B i).Carrier),
      Kernel (iota_U i) b → vkX.quot.toFun ((iota_ext i).toFun b) = pi1X.one := by
    intro i b hb
    exact vkX.kills i b ((h_same_ker i b).mp hb)
  let phi : GroupHom pi1X pi1M := vkX.desc pi1M vkM.quot hM_kills_C
  let psi : GroupHom pi1M pi1X := vkM.desc pi1X vkX.quot hX_kills_U
  let comp_id : GroupHom pi1M pi1M :=
    { toFun := fun g => phi.toFun (psi.toFun g)
      map_one := by rw [psi.map_one, phi.map_one]
      map_mul := fun a b => by rw [psi.map_mul, phi.map_mul] }
  let idM : GroupHom pi1M pi1M :=
    { toFun := fun g => g
      map_one := rfl
      map_mul := fun _ _ => rfl }
  have h_eq_on_ext : ∀ x : G_ext.Carrier, comp_id.toFun (vkM.quot.toFun x) = idM.toFun (vkM.quot.toFun x) := by
    intro x
    change phi.toFun (psi.toFun (vkM.quot.toFun x)) = vkM.quot.toFun x
    rw [vkM.desc_comp pi1X vkX.quot hX_kills_U x]
    rw [vkX.desc_comp pi1M vkM.quot hM_kills_C x]
  intro g
  have hg : phi.toFun (psi.toFun g) = g := vkM.uniq pi1M comp_id idM h_eq_on_ext g
  rw [← hg, hX_triv (psi.toFun g), phi.map_one]

/-- Concrete check that the boundary projection `Z^3 x Z/2 -> Z^3` kills `(0, 1)`
and preserves `(n1, n2, n3, 0)` identically on both sides. -/
def boundaryProj (v : Int × Int × Int × Bool) : Int × Int × Int :=
  (v.1, v.2.1, v.2.2.1)

theorem boundaryProj_kernel_char (v : Int × Int × Int × Bool) :
    boundaryProj v = (0, 0, 0) ↔ (v.1 = 0 ∧ v.2.1 = 0 ∧ v.2.2.1 = 0) := by
  rcases v with ⟨v1, v2, v3, b⟩
  unfold boundaryProj
  constructor
  · intro h
    cases h
    exact ⟨rfl, rfl, rfl⟩
  · rintro ⟨h1, h2, h3⟩
    rw [h1, h2, h3]

end G2Proof.Topology
