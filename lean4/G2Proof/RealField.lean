import G2Proof.ExactRat

/-!
# Axiomatized Archimedean Ordered Real Field (`RealField`)

Provides a self-contained `class OrderedRealField R` (no global axioms, no
Mathlib dependency) equipped with an order-preserving embedding `ofQ : ExactQ -> R`,
square roots of nonnegative elements, and the Archimedean property, together with
derived algebraic lemmas used by Banach contraction and Section 6 gauge removal.
-/

namespace G2Proof

open ExactQ

class OrderedRealField (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  inv : R → R
  le : R → R → Prop
  lt : R → R → Prop
  ofQ : ExactQ → R
  sqrt : R → R
  -- Field axioms
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_left_neg : ∀ a, add (neg a) a = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one
  -- Order axioms
  le_refl : ∀ a, le a a
  le_trans : ∀ {a b c}, le a b → le b c → le a c
  le_antisymm : ∀ {a b}, le a b → le b a → a = b
  le_total : ∀ a b, le a b ∨ le b a
  lt_iff_le_not_le : ∀ a b, lt a b ↔ (le a b ∧ ¬ le b a)
  add_le_add_left : ∀ {a b}, le a b → ∀ c, le (add c a) (add c b)
  mul_nonneg : ∀ {a b}, le zero a → le zero b → le zero (mul a b)
  -- Embedding of ExactQ
  ofQ_zero : ofQ ExactQ.zero = zero
  ofQ_one : ofQ ExactQ.one = one
  ofQ_add : ∀ p q, ofQ (p + q) = add (ofQ p) (ofQ q)
  ofQ_neg : ∀ p, ofQ (-p) = neg (ofQ p)
  ofQ_mul : ∀ p q, ofQ (p * q) = mul (ofQ p) (ofQ q)
  ofQ_eqv : ∀ {p q}, p ≈q q → ofQ p = ofQ q
  ofQ_le : ∀ {p q}, p ≤q q → le (ofQ p) (ofQ q)
  ofQ_lt : ∀ {p q}, p <q q → lt (ofQ p) (ofQ q)
  -- Square root on nonnegative reals
  sqrt_nonneg : ∀ x, le zero (sqrt x)
  sqrt_sq : ∀ {x}, le zero x → mul (sqrt x) (sqrt x) = x
  -- Archimedean property
  archimedean : ∀ x y, lt zero x → ∃ n : Nat, lt y (mul (ofQ (ExactQ.ofNat n)) x)

namespace OrderedRealField

variable {R : Type} [F : OrderedRealField R]

def sub (a b : R) : R := F.add a (F.neg b)
def div (a b : R) : R := F.mul a (F.inv b)
def ofNatR (n : Nat) : R := F.ofQ (ExactQ.ofNat n)

def pow (a : R) : Nat → R
  | 0 => F.one
  | n + 1 => F.mul a (pow a n)

theorem add_zero (a : R) : F.add a F.zero = a := by
  rw [F.add_comm, F.zero_add]

theorem add_right_neg (a : R) : F.add a (F.neg a) = F.zero := by
  rw [F.add_comm, F.add_left_neg]

theorem mul_one (a : R) : F.mul a F.one = a := by
  rw [F.mul_comm, F.one_mul]

theorem right_distrib (a b c : R) : F.mul (F.add a b) c = F.add (F.mul a c) (F.mul b c) := by
  rw [F.mul_comm, F.left_distrib, F.mul_comm c a, F.mul_comm c b]

theorem add_left_cancel {a b c : R} (h : F.add a b = F.add a c) : b = c := by
  have h1 := congrArg (F.add (F.neg a)) h
  rw [← F.add_assoc, ← F.add_assoc, F.add_left_neg, F.zero_add, F.zero_add] at h1
  exact h1

theorem mul_zero (a : R) : F.mul a F.zero = F.zero := by
  have h : F.add (F.mul a F.zero) (F.mul a F.zero) = F.add (F.mul a F.zero) F.zero := by
    rw [← F.left_distrib, F.zero_add, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : R) : F.mul F.zero a = F.zero := by
  rw [F.mul_comm, mul_zero]

theorem neg_eq_of_add_eq_zero {a b : R} (h : F.add a b = F.zero) : F.neg a = b := by
  apply add_left_cancel (a := a)
  rw [add_right_neg, h]

theorem neg_neg (a : R) : F.neg (F.neg a) = a :=
  neg_eq_of_add_eq_zero (F.add_left_neg a)

theorem neg_mul (a b : R) : F.mul (F.neg a) b = F.neg (F.mul a b) := by
  symm
  apply neg_eq_of_add_eq_zero
  rw [← right_distrib, add_right_neg, zero_mul]

theorem mul_neg (a b : R) : F.mul a (F.neg b) = F.neg (F.mul a b) := by
  rw [F.mul_comm, neg_mul, F.mul_comm]

theorem sub_self (a : R) : sub a a = F.zero := add_right_neg a

theorem sub_zero (a : R) : sub a F.zero = a := by
  unfold sub
  have h0 : F.neg F.zero = F.zero := neg_eq_of_add_eq_zero (F.zero_add F.zero)
  rw [h0, add_zero]

theorem add_sub_cancel (a b : R) : F.add (sub a b) b = a := by
  unfold sub
  rw [F.add_assoc, F.add_left_neg, add_zero]

theorem sub_add_cancel (a b : R) : sub (F.add a b) b = a := by
  unfold sub
  rw [F.add_assoc, add_right_neg, add_zero]

theorem sub_mul (a b c : R) : F.mul (sub a b) c = sub (F.mul a c) (F.mul b c) := by
  unfold sub
  rw [right_distrib, neg_mul]

theorem mul_sub (a b c : R) : F.mul a (sub b c) = sub (F.mul a b) (F.mul a c) := by
  unfold sub
  rw [F.left_distrib, mul_neg]

theorem inv_mul_cancel {a : R} (ha : a ≠ F.zero) : F.mul (F.inv a) a = F.one := by
  rw [F.mul_comm, F.mul_inv_cancel a ha]

theorem mul_div_cancel {a b : R} (hb : b ≠ F.zero) : F.mul (div a b) b = a := by
  unfold div
  rw [F.mul_assoc, inv_mul_cancel hb, mul_one]

theorem div_mul_cancel {a b : R} (hb : b ≠ F.zero) : F.mul b (div a b) = a := by
  rw [F.mul_comm, mul_div_cancel hb]

-- Order derived lemmas
theorem le_of_lt {a b : R} (h : F.lt a b) : F.le a b :=
  (F.lt_iff_le_not_le a b).mp h |>.1

theorem not_le_of_lt {a b : R} (h : F.lt a b) : ¬ F.le b a :=
  (F.lt_iff_le_not_le a b).mp h |>.2

theorem lt_irrefl (a : R) : ¬ F.lt a a := fun h => not_le_of_lt h (F.le_refl a)

theorem ne_of_gt {a b : R} (h : F.lt b a) : a ≠ b := by
  intro heq; subst heq; exact lt_irrefl a h

theorem lt_of_not_le {a b : R} (h : ¬ F.le a b) : F.lt b a := by
  rw [F.lt_iff_le_not_le]
  rcases F.le_total a b with hab | hba
  · exact absurd hab h
  · exact ⟨hba, h⟩

theorem lt_of_le_of_lt {a b c : R} (hab : F.le a b) (hbc : F.lt b c) : F.lt a c := by
  rw [F.lt_iff_le_not_le]
  refine ⟨F.le_trans hab (le_of_lt hbc), ?_⟩
  intro hca
  exact not_le_of_lt hbc (F.le_trans hca hab)

theorem lt_of_lt_of_le {a b c : R} (hab : F.lt a b) (hbc : F.le b c) : F.lt a c := by
  rw [F.lt_iff_le_not_le]
  refine ⟨F.le_trans (le_of_lt hab) hbc, ?_⟩
  intro hca
  exact not_le_of_lt hab (F.le_trans hbc hca)

theorem lt_trans {a b c : R} (hab : F.lt a b) (hbc : F.lt b c) : F.lt a c :=
  lt_of_le_of_lt (le_of_lt hab) hbc

theorem add_le_add_right {a b : R} (h : F.le a b) (c : R) : F.le (F.add a c) (F.add b c) := by
  rw [F.add_comm a c, F.add_comm b c]
  exact F.add_le_add_left h c

theorem add_le_add {a b c d : R} (h1 : F.le a b) (h2 : F.le c d) :
    F.le (F.add a c) (F.add b d) :=
  F.le_trans (add_le_add_right h1 c) (F.add_le_add_left h2 b)

theorem add_lt_add_left {a b : R} (h : F.lt a b) (c : R) : F.lt (F.add c a) (F.add c b) := by
  rw [F.lt_iff_le_not_le]
  refine ⟨F.add_le_add_left (le_of_lt h) c, ?_⟩
  intro hcb
  have hba := F.add_le_add_left hcb (F.neg c)
  rw [← F.add_assoc, ← F.add_assoc, F.add_left_neg, F.zero_add, F.zero_add] at hba
  exact not_le_of_lt h hba

theorem add_lt_add_right {a b : R} (h : F.lt a b) (c : R) : F.lt (F.add a c) (F.add b c) := by
  rw [F.add_comm a c, F.add_comm b c]
  exact add_lt_add_left h c

theorem add_lt_add {a b c d : R} (h1 : F.lt a b) (h2 : F.lt c d) :
    F.lt (F.add a c) (F.add b d) :=
  lt_trans (add_lt_add_right h1 c) (add_lt_add_left h2 b)

theorem sub_nonneg_of_le {a b : R} (h : F.le a b) : F.le F.zero (sub b a) := by
  have h1 := add_le_add_right h (F.neg a)
  rw [add_right_neg] at h1
  exact h1

theorem le_of_sub_nonneg {a b : R} (h : F.le F.zero (sub b a)) : F.le a b := by
  have h1 := add_le_add_right h a
  rw [F.zero_add, add_sub_cancel] at h1
  exact h1

theorem sub_pos_of_lt {a b : R} (h : F.lt a b) : F.lt F.zero (sub b a) := by
  have h1 := add_lt_add_right h (F.neg a)
  rw [add_right_neg] at h1
  exact h1

theorem lt_of_sub_pos {a b : R} (h : F.lt F.zero (sub b a)) : F.lt a b := by
  have h1 := add_lt_add_right h a
  rw [F.zero_add, add_sub_cancel] at h1
  exact h1

theorem neg_le_neg {a b : R} (h : F.le a b) : F.le (F.neg b) (F.neg a) := by
  have h1 := F.add_le_add_left (add_le_add_right h (F.neg b)) (F.neg a)
  rw [← F.add_assoc, F.add_left_neg, F.zero_add, add_right_neg, add_zero] at h1
  exact h1

theorem sub_le_sub_left {a b : R} (h : F.le a b) (c : R) : F.le (sub c b) (sub c a) :=
  F.add_le_add_left (neg_le_neg h) c

theorem sub_le_sub_right {a b : R} (h : F.le a b) (c : R) : F.le (sub a c) (sub b c) :=
  add_le_add_right h (F.neg c)

theorem mul_le_mul_of_nonneg_left {a b c : R} (h : F.le a b) (hc : F.le F.zero c) :
    F.le (F.mul c a) (F.mul c b) := by
  apply le_of_sub_nonneg
  rw [← mul_sub]
  exact F.mul_nonneg hc (sub_nonneg_of_le h)

theorem mul_le_mul_of_nonneg_right {a b c : R} (h : F.le a b) (hc : F.le F.zero c) :
    F.le (F.mul a c) (F.mul b c) := by
  rw [F.mul_comm a c, F.mul_comm b c]
  exact mul_le_mul_of_nonneg_left h hc

theorem mul_pos {a b : R} (ha : F.lt F.zero a) (hb : F.lt F.zero b) : F.lt F.zero (F.mul a b) := by
  rw [F.lt_iff_le_not_le]
  refine ⟨F.mul_nonneg (le_of_lt ha) (le_of_lt hb), ?_⟩
  intro hle
  have hzero : F.mul a b = F.zero := F.le_antisymm hle (F.mul_nonneg (le_of_lt ha) (le_of_lt hb))
  have ha_ne : a ≠ F.zero := ne_of_gt ha
  have hb0 : b = F.zero := by
    calc b = F.mul F.one b := (F.one_mul b).symm
         _ = F.mul (F.mul (F.inv a) a) b := by rw [inv_mul_cancel ha_ne]
         _ = F.mul (F.inv a) (F.mul a b) := F.mul_assoc _ _ _
         _ = F.mul (F.inv a) F.zero := by rw [hzero]
         _ = F.zero := mul_zero _
  exact ne_of_gt hb hb0

theorem mul_lt_mul_of_pos_left {a b c : R} (h : F.lt a b) (hc : F.lt F.zero c) :
    F.lt (F.mul c a) (F.mul c b) := by
  apply lt_of_sub_pos
  rw [← mul_sub]
  exact mul_pos hc (sub_pos_of_lt h)

theorem mul_lt_mul_of_pos_right {a b c : R} (h : F.lt a b) (hc : F.lt F.zero c) :
    F.lt (F.mul a c) (F.mul b c) := by
  rw [F.mul_comm a c, F.mul_comm b c]
  exact mul_lt_mul_of_pos_left h hc

theorem zero_lt_one : F.lt F.zero F.one := by
  have h : ExactQ.zero <q ExactQ.one := by decide
  have h1 := F.ofQ_lt h
  rw [F.ofQ_zero, F.ofQ_one] at h1
  exact h1

theorem inv_pos {a : R} (ha : F.lt F.zero a) : F.lt F.zero (F.inv a) := by
  apply lt_of_not_le
  intro hle
  have h1 : F.le (F.mul a (F.inv a)) (F.mul a F.zero) :=
    mul_le_mul_of_nonneg_left hle (le_of_lt ha)
  rw [F.mul_inv_cancel a (ne_of_gt ha), mul_zero] at h1
  exact not_le_of_lt zero_lt_one h1

theorem div_pos {a b : R} (ha : F.lt F.zero a) (hb : F.lt F.zero b) : F.lt F.zero (div a b) :=
  mul_pos ha (inv_pos hb)

theorem div_nonneg {a b : R} (ha : F.le F.zero a) (hb : F.lt F.zero b) : F.le F.zero (div a b) :=
  F.mul_nonneg ha (le_of_lt (inv_pos hb))

theorem le_of_mul_le_mul_left {a b c : R} (h : F.le (F.mul c a) (F.mul c b)) (hc : F.lt F.zero c) :
    F.le a b := by
  have h1 := mul_le_mul_of_nonneg_left h (le_of_lt (inv_pos hc))
  rw [← F.mul_assoc, ← F.mul_assoc, inv_mul_cancel (ne_of_gt hc), F.one_mul, F.one_mul] at h1
  exact h1

theorem lt_of_mul_lt_mul_left {a b c : R} (h : F.lt (F.mul c a) (F.mul c b)) (hc : F.lt F.zero c) :
    F.lt a b := by
  have h1 := mul_lt_mul_of_pos_left h (inv_pos hc)
  rw [← F.mul_assoc, ← F.mul_assoc, inv_mul_cancel (ne_of_gt hc), F.one_mul, F.one_mul] at h1
  exact h1

theorem ofNatR_zero : ofNatR (R := R) 0 = F.zero := F.ofQ_zero

theorem ofNatR_succ (n : Nat) : ofNatR (R := R) (n + 1) = F.add (ofNatR n) F.one := by
  unfold ofNatR
  rw [← F.ofQ_one, ← F.ofQ_add]
  apply F.ofQ_eqv
  have h_add : ExactQ.ofNat n + ExactQ.one ≈q ⟨(n : Int) + 1, 1, Nat.zero_lt_one⟩ := by
    unfold ExactQ.ofNat ExactQ.one ExactQ.ofInt
    change ExactQ.add ⟨(n : Int), 1, _⟩ ⟨1, 1, _⟩ ≈q _
    unfold ExactQ.add
    have h1 := ExactQ.mkRed_eqv ((n : Int) * 1 + 1 * 1) (1 * 1) (Nat.mul_pos Nat.zero_lt_one Nat.zero_lt_one)
    refine ExactQ.eqv_trans h1 ?_
    unfold ExactQ.eqv; dsimp only; omega
  exact ExactQ.eqv_symm (ExactQ.eqv_trans h_add (by unfold ExactQ.eqv ExactQ.ofNat; dsimp only; omega))

theorem ofNatR_nonneg (n : Nat) : F.le F.zero (ofNatR (R := R) n) := by
  induction n with
  | zero => rw [ofNatR_zero]; exact F.le_refl _
  | succ k ih =>
    rw [ofNatR_succ]
    have h := add_le_add ih (le_of_lt zero_lt_one)
    rw [F.zero_add] at h
    exact h

theorem pow_nonneg {a : R} (ha : F.le F.zero a) (n : Nat) : F.le F.zero (pow a n) := by
  induction n with
  | zero => exact le_of_lt zero_lt_one
  | succ k ih => exact F.mul_nonneg ha ih

theorem pow_pos {a : R} (ha : F.lt F.zero a) (n : Nat) : F.lt F.zero (pow a n) := by
  induction n with
  | zero => exact zero_lt_one
  | succ k ih => exact mul_pos ha ih

theorem pow_add (a : R) (m n : Nat) : pow a (m + n) = F.mul (pow a m) (pow a n) := by
  induction m with
  | zero =>
    rw [Nat.zero_add]
    change pow a n = F.mul F.one (pow a n)
    rw [F.one_mul]
  | succ k ih =>
    rw [Nat.succ_add]
    change F.mul a (pow a (k + n)) = F.mul (F.mul a (pow a k)) (pow a n)
    rw [ih, F.mul_assoc]

theorem pow_mul_le_pow_mul {a b : R} (ha : F.le F.zero a) (hab : F.le a b) (n : Nat) :
    F.le (pow a n) (pow b n) := by
  induction n with
  | zero => exact F.le_refl _
  | succ k ih =>
    have hb : F.le F.zero b := F.le_trans ha hab
    exact F.le_trans
      (mul_le_mul_of_nonneg_left ih ha)
      (mul_le_mul_of_nonneg_right hab (pow_nonneg hb k))

/-- Bernoulli's inequality: for `h >= 0`, `1 + n * h <= (1 + h)^n`. -/
theorem bernoulli_le {h : R} (hh : F.le F.zero h) (n : Nat) :
    F.le (F.add F.one (F.mul (ofNatR n) h)) (pow (F.add F.one h) n) := by
  induction n with
  | zero =>
    rw [ofNatR_zero, zero_mul, add_zero]
    exact F.le_refl _
  | succ k ih =>
    have h1h : F.le F.zero (F.add F.one h) := by
      have := add_le_add (le_of_lt zero_lt_one) hh
      rw [F.zero_add] at this
      exact this
    have step1 := mul_le_mul_of_nonneg_left ih h1h
    have expand : F.mul (F.add F.one h) (F.add F.one (F.mul (ofNatR k) h))
        = F.add (F.add F.one (F.mul (ofNatR (k + 1)) h)) (F.mul (ofNatR k) (F.mul h h)) := by
      rw [ofNatR_succ, right_distrib, F.one_mul]
      rw [right_distrib, F.one_mul, F.left_distrib, mul_one]
      have hcomm : F.mul h (F.mul (ofNatR k) h) = F.mul (ofNatR k) (F.mul h h) := by
        rw [← F.mul_assoc, F.mul_comm h (ofNatR k), F.mul_assoc]
      rw [hcomm, F.add_assoc, F.add_assoc, F.add_assoc]
    have hrem : F.le F.zero (F.mul (ofNatR k) (F.mul h h)) :=
      F.mul_nonneg (ofNatR_nonneg k) (F.mul_nonneg hh hh)
    have hle : F.le (F.add F.one (F.mul (ofNatR (k + 1)) h))
                    (F.add (F.add F.one (F.mul (ofNatR (k + 1)) h)) (F.mul (ofNatR k) (F.mul h h))) := by
      have h0 := F.add_le_add_left hrem (F.add F.one (F.mul (ofNatR (k + 1)) h))
      rw [add_zero] at h0
      exact h0
    rw [← expand] at hle
    exact F.le_trans hle step1

/-- For `0 <= q < 1` and `eps > 0`, there exists `N` such that `q^N < eps`. -/
theorem pow_lt_of_lt_one {q eps : R} (hq0 : F.le F.zero q) (hq1 : F.lt q F.one) (heps : F.lt F.zero eps) :
    ∃ N : Nat, F.lt (pow q N) eps := by
  by_cases hqz : q = F.zero
  · refine ⟨1, ?_⟩
    subst hqz
    change F.lt (F.mul F.zero F.one) eps
    rw [zero_mul]
    exact heps
  · have hq_pos : F.lt F.zero q := by
      rw [F.lt_iff_le_not_le]
      refine ⟨hq0, ?_⟩
      intro hle
      exact hqz (F.le_antisymm hle hq0)
    let h : R := div (sub F.one q) q
    have hh_pos : F.lt F.zero h := div_pos (sub_pos_of_lt hq1) hq_pos
    have h_one_add : F.add F.one h = F.inv q := by
      have hq_ne := ne_of_gt hq_pos
      have hmul : F.mul q (F.add F.one h) = F.mul q (F.inv q) := by
        rw [F.left_distrib, mul_one, F.mul_inv_cancel q hq_ne]
        unfold h
        rw [div_mul_cancel hq_ne, F.add_comm, add_sub_cancel]
      have h2 := congrArg (F.mul (F.inv q)) hmul
      rw [← F.mul_assoc, ← F.mul_assoc, inv_mul_cancel hq_ne, F.one_mul, F.one_mul] at h2
      exact h2
    rcases F.archimedean h (F.inv eps) hh_pos with ⟨N, hN⟩
    refine ⟨N, ?_⟩
    have hbern := bernoulli_le (le_of_lt hh_pos) N
    rw [h_one_add] at hbern
    have hN1 : F.lt (F.inv eps) (F.add F.one (F.mul (ofNatR N) h)) := by
      have h0 : F.lt (F.mul (ofNatR N) h) (F.add F.one (F.mul (ofNatR N) h)) := by
        have := add_lt_add_right zero_lt_one (F.mul (ofNatR N) h)
        rw [F.zero_add] at this
        exact this
      exact lt_trans hN h0
    have hinv_lt : F.lt (F.inv eps) (pow (F.inv q) N) := lt_of_lt_of_le hN1 hbern
    have hpow_inv_all : ∀ m : Nat, F.mul (pow q m) (pow (F.inv q) m) = F.one := by
      intro m
      induction m with
      | zero => exact F.one_mul F.one
      | succ k ih =>
        change F.mul (F.mul q (pow q k)) (F.mul (F.inv q) (pow (F.inv q) k)) = F.one
        calc
          F.mul (F.mul q (pow q k)) (F.mul (F.inv q) (pow (F.inv q) k))
              = F.mul (F.mul q (F.inv q)) (F.mul (pow q k) (pow (F.inv q) k)) := by
                rw [F.mul_assoc, F.mul_assoc]
                congr 1
                rw [← F.mul_assoc, F.mul_comm (pow q k) (F.inv q), F.mul_assoc]
          _ = F.mul F.one F.one := by rw [F.mul_inv_cancel q (ne_of_gt hq_pos), ih]
          _ = F.one := F.one_mul F.one
    have hpow_inv : F.mul (pow q N) (pow (F.inv q) N) = F.one := hpow_inv_all N
    have hqN_pos : F.lt F.zero (pow q N) := pow_pos hq_pos N
    have hmul_pos : F.lt F.zero (F.mul eps (pow q N)) := mul_pos heps hqN_pos
    have hstep := mul_lt_mul_of_pos_right hinv_lt hmul_pos
    have hlhs : F.mul (F.inv eps) (F.mul eps (pow q N)) = pow q N := by
      rw [← F.mul_assoc, inv_mul_cancel (ne_of_gt heps), F.one_mul]
    have hrhs : F.mul (pow (F.inv q) N) (F.mul eps (pow q N)) = eps := by
      rw [F.mul_comm eps (pow q N), ← F.mul_assoc, F.mul_comm (pow (F.inv q) N) (pow q N), hpow_inv, F.one_mul]
    rw [hlhs, hrhs] at hstep
    exact hstep

/-- If `a >= 0` and `a^2 < b` with `b >= 0`, then `a < sqrt b`. -/
theorem lt_sqrt_of_sq_lt {a b : R} (ha : F.le F.zero a) (hb : F.le F.zero b)
    (hsq : F.lt (F.mul a a) b) : F.lt a (F.sqrt b) := by
  apply lt_of_not_le
  intro hle
  have h1 : F.le (F.mul (F.sqrt b) (F.sqrt b)) (F.mul a a) :=
    F.le_trans
      (mul_le_mul_of_nonneg_left hle (F.sqrt_nonneg b))
      (mul_le_mul_of_nonneg_right hle ha)
  rw [F.sqrt_sq hb] at h1
  exact not_le_of_lt hsq h1

/-- If `x <= eps` for every `eps > 0`, then `x <= 0`. -/
theorem le_zero_of_forall_pos_le {x : R} (h : ∀ eps, F.lt F.zero eps → F.le x eps) :
    F.le x F.zero := by
  apply Classical.byContradiction
  intro hnot
  have hxpos : F.lt F.zero x := lt_of_not_le hnot
  have htwo : F.lt F.zero (ofNatR (R := R) 2) := by
    have h2q : ExactQ.zero <q ExactQ.ofNat 2 := by decide
    have := F.ofQ_lt h2q
    rw [F.ofQ_zero] at this
    exact this
  let half_x := div x (ofNatR 2)
  have hhalf_pos : F.lt F.zero half_x := div_pos hxpos htwo
  have hle := h half_x hhalf_pos
  have h2eq : F.mul (ofNatR (R := R) 2) half_x = x := div_mul_cancel (ne_of_gt htwo)
  have h2x : F.add half_x half_x = x := by
    have h2def : ofNatR (R := R) 2 = F.add F.one F.one := by
      rw [ofNatR_succ 1, ofNatR_succ 0, ofNatR_zero, F.zero_add]
    rw [h2def, right_distrib, F.one_mul] at h2eq
    exact h2eq
  have hlt : F.lt half_x x := by
    rw [← h2x]
    have h1 := F.add_lt_add_left hhalf_pos half_x
    rw [add_zero] at h1
    exact h1
  exact not_le_of_lt hlt hle

end OrderedRealField
end G2Proof
