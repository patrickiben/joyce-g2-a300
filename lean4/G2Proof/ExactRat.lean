/-!
# Exact Rational Arithmetic Kernel (`ExactRat`)

Self-contained exact rational numbers with positive integer denominators and
kernel-decidable equivalence and order relations, independent of external
libraries and avoiding `native_decide`.
-/

namespace G2Proof

/-- Exact rational number represented as `num / den` with `den > 0`. -/
structure ExactQ where
  num : Int
  den : Nat
  den_pos : 0 < den
  deriving Repr

namespace ExactQ

/-- Reduce a fraction by `Nat.gcd` to keep intermediate integer sizes compact. -/
def mkRed (n : Int) (d : Nat) (hd : 0 < d) : ExactQ :=
  let g := Nat.gcd n.natAbs d
  if hg : 0 < g then
    { num := n / (g : Int)
      den := d / g
      den_pos := Nat.div_pos (Nat.le_of_dvd hd (Nat.gcd_dvd_right _ _)) hg }
  else
    { num := n, den := d, den_pos := hd }

def ofInt (n : Int) : ExactQ := ⟨n, 1, Nat.zero_lt_one⟩
def ofNat (n : Nat) : ExactQ := ⟨(n : Int), 1, Nat.zero_lt_one⟩

def frac (n : Int) (d : Nat) (hd : 0 < d := by decide) : ExactQ :=
  mkRed n d hd

def zero : ExactQ := ofInt 0
def one : ExactQ := ofInt 1

/-- Cross-multiplied mathematical equality in Q. -/
def eqv (a b : ExactQ) : Prop := a.num * (b.den : Int) = b.num * (a.den : Int)

/-- Cross-multiplied strict inequality `a < b` in Q. -/
def lt (a b : ExactQ) : Prop := a.num * (b.den : Int) < b.num * (a.den : Int)

/-- Cross-multiplied non-strict inequality `a <= b` in Q. -/
def le (a b : ExactQ) : Prop := a.num * (b.den : Int) ≤ b.num * (a.den : Int)

instance : DecidableRel eqv := fun _ _ => inferInstanceAs (Decidable (_ = _))
instance : DecidableRel lt  := fun _ _ => inferInstanceAs (Decidable (_ < _))
instance : DecidableRel le  := fun _ _ => inferInstanceAs (Decidable (_ ≤ _))

def add (a b : ExactQ) : ExactQ :=
  mkRed (a.num * (b.den : Int) + b.num * (a.den : Int)) (a.den * b.den)
    (Nat.mul_pos a.den_pos b.den_pos)

def neg (a : ExactQ) : ExactQ :=
  ⟨-a.num, a.den, a.den_pos⟩

def sub (a b : ExactQ) : ExactQ := add a (neg b)

def mul (a b : ExactQ) : ExactQ :=
  mkRed (a.num * b.num) (a.den * b.den) (Nat.mul_pos a.den_pos b.den_pos)

def sq (a : ExactQ) : ExactQ := mul a a

def powRaw (a : ExactQ) (n : Nat) : ExactQ :=
  ⟨a.num ^ n, a.den ^ n, Nat.pow_pos a.den_pos⟩

def div2 (a : ExactQ) : ExactQ :=
  mkRed a.num (2 * a.den) (Nat.mul_pos (by decide) a.den_pos)

instance : Add ExactQ := ⟨add⟩
instance : Neg ExactQ := ⟨neg⟩
instance : Sub ExactQ := ⟨sub⟩
instance : Mul ExactQ := ⟨mul⟩

infix:50 " ≈q " => eqv
infix:50 " <q " => lt
infix:50 " ≤q " => le

theorem eqv_refl (a : ExactQ) : a ≈q a := rfl

theorem eqv_symm {a b : ExactQ} (h : a ≈q b) : b ≈q a := h.symm

theorem mkRed_eqv (n : Int) (d : Nat) (hd : 0 < d) :
    mkRed n d hd ≈q ⟨n, d, hd⟩ := by
  unfold mkRed eqv
  dsimp only
  split
  · rename_i hg
    have hdvd_d : Nat.gcd n.natAbs d ∣ d := Nat.gcd_dvd_right _ _
    have hdvd_n_nat : Nat.gcd n.natAbs d ∣ n.natAbs := Nat.gcd_dvd_left _ _
    have hdvd_n : ((Nat.gcd n.natAbs d : Nat) : Int) ∣ n := Int.ofNat_dvd_left.mpr hdvd_n_nat
    have hd_eq : ((d / Nat.gcd n.natAbs d : Nat) : Int) * (Nat.gcd n.natAbs d : Int) = (d : Int) := by
      exact_mod_cast Nat.div_mul_cancel hdvd_d
    have hn_eq : (n / (Nat.gcd n.natAbs d : Int)) * (Nat.gcd n.natAbs d : Int) = n :=
      Int.ediv_mul_cancel hdvd_n
    have hg_ne : (Nat.gcd n.natAbs d : Int) ≠ 0 := Int.ofNat_ne_zero.mpr (Nat.ne_of_gt hg)
    apply Int.eq_of_mul_eq_mul_right hg_ne
    calc
      (n / (Nat.gcd n.natAbs d : Int) * (d : Int)) * (Nat.gcd n.natAbs d : Int)
          = (n / (Nat.gcd n.natAbs d : Int) * (Nat.gcd n.natAbs d : Int)) * (d : Int) := by
            rw [Int.mul_right_comm]
      _ = n * (d : Int) := by rw [hn_eq]
      _ = n * (((d / Nat.gcd n.natAbs d : Nat) : Int) * (Nat.gcd n.natAbs d : Int)) := by
            rw [hd_eq]
      _ = (n * ((d / Nat.gcd n.natAbs d : Nat) : Int)) * (Nat.gcd n.natAbs d : Int) := by
            rw [Int.mul_assoc]
  · rfl

theorem eqv_trans {a b c : ExactQ} (hab : a ≈q b) (hbc : b ≈q c) : a ≈q c := by
  unfold eqv at *
  have hb_ne : (b.den : Int) ≠ 0 := Int.ofNat_ne_zero.mpr (Nat.ne_of_gt b.den_pos)
  apply Int.eq_of_mul_eq_mul_right hb_ne
  calc
    a.num * (c.den : Int) * (b.den : Int)
        = (a.num * (b.den : Int)) * (c.den : Int) := by rw [Int.mul_right_comm]
    _ = (b.num * (a.den : Int)) * (c.den : Int) := by rw [hab]
    _ = (b.num * (c.den : Int)) * (a.den : Int) := by
          rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
    _ = (c.num * (b.den : Int)) * (a.den : Int) := by rw [hbc]
    _ = c.num * (a.den : Int) * (b.den : Int) := by rw [Int.mul_right_comm]

theorem lt_iff_of_eqv {a b c d : ExactQ} (hac : a ≈q c) (hbd : b ≈q d) :
    (a <q b) ↔ (c <q d) := by
  unfold eqv lt at *
  have ha_pos : (0 : Int) < (a.den : Int) := Int.natCast_pos.mpr a.den_pos
  have hb_pos : (0 : Int) < (b.den : Int) := Int.natCast_pos.mpr b.den_pos
  have hc_pos : (0 : Int) < (c.den : Int) := Int.natCast_pos.mpr c.den_pos
  have hd_pos : (0 : Int) < (d.den : Int) := Int.natCast_pos.mpr d.den_pos
  have hcd_pos : (0 : Int) < (c.den : Int) * (d.den : Int) := Int.mul_pos hc_pos hd_pos
  have hab_pos : (0 : Int) < (a.den : Int) * (b.den : Int) := Int.mul_pos ha_pos hb_pos
  constructor
  · intro h
    have h1 : (a.num * (b.den : Int)) * ((c.den : Int) * (d.den : Int))
            < (b.num * (a.den : Int)) * ((c.den : Int) * (d.den : Int)) :=
      Int.mul_lt_mul_of_pos_right h hcd_pos
    have lhs_eq : (a.num * (b.den : Int)) * ((c.den : Int) * (d.den : Int))
                = (c.num * (d.den : Int)) * ((a.den : Int) * (b.den : Int)) := by
      calc
        a.num * (b.den : Int) * ((c.den : Int) * (d.den : Int))
            = (a.num * (c.den : Int)) * ((b.den : Int) * (d.den : Int)) := by
              simp [Int.mul_assoc, Int.mul_left_comm]
        _ = (c.num * (a.den : Int)) * ((b.den : Int) * (d.den : Int)) := by rw [hac]
        _ = c.num * (d.den : Int) * ((a.den : Int) * (b.den : Int)) := by
              simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
    have rhs_eq : (b.num * (a.den : Int)) * ((c.den : Int) * (d.den : Int))
                = (d.num * (c.den : Int)) * ((a.den : Int) * (b.den : Int)) := by
      calc
        b.num * (a.den : Int) * ((c.den : Int) * (d.den : Int))
            = (b.num * (d.den : Int)) * ((a.den : Int) * (c.den : Int)) := by
              simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
        _ = (d.num * (b.den : Int)) * ((a.den : Int) * (c.den : Int)) := by rw [hbd]
        _ = d.num * (c.den : Int) * ((a.den : Int) * (b.den : Int)) := by
              simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
    rw [lhs_eq, rhs_eq] at h1
    exact Int.lt_of_mul_lt_mul_right h1 (Int.le_of_lt hab_pos)
  · intro h
    have h1 : (c.num * (d.den : Int)) * ((a.den : Int) * (b.den : Int))
            < (d.num * (c.den : Int)) * ((a.den : Int) * (b.den : Int)) :=
      Int.mul_lt_mul_of_pos_right h hab_pos
    have lhs_eq : (c.num * (d.den : Int)) * ((a.den : Int) * (b.den : Int))
                = (a.num * (b.den : Int)) * ((c.den : Int) * (d.den : Int)) := by
      calc
        c.num * (d.den : Int) * ((a.den : Int) * (b.den : Int))
            = (c.num * (a.den : Int)) * ((b.den : Int) * (d.den : Int)) := by
              simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
        _ = (a.num * (c.den : Int)) * ((b.den : Int) * (d.den : Int)) := by rw [← hac]
        _ = a.num * (b.den : Int) * ((c.den : Int) * (d.den : Int)) := by
              simp [Int.mul_assoc, Int.mul_left_comm]
    have rhs_eq : (d.num * (c.den : Int)) * ((a.den : Int) * (b.den : Int))
                = (b.num * (a.den : Int)) * ((c.den : Int) * (d.den : Int)) := by
      calc
        d.num * (c.den : Int) * ((a.den : Int) * (b.den : Int))
            = (d.num * (b.den : Int)) * ((a.den : Int) * (c.den : Int)) := by
              simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
        _ = (b.num * (d.den : Int)) * ((a.den : Int) * (c.den : Int)) := by rw [← hbd]
        _ = b.num * (a.den : Int) * ((c.den : Int) * (d.den : Int)) := by
              simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
    rw [lhs_eq, rhs_eq] at h1
    exact Int.lt_of_mul_lt_mul_right h1 (Int.le_of_lt hcd_pos)

end ExactQ
end G2Proof
