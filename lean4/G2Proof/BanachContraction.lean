import G2Proof.RealField

/-!
# From-Scratch Banach Contraction Mapping Theorem (`BanachContraction`)

Machine-checked proof (zero `sorry`, zero external libraries) of the Banach
Contraction Mapping Theorem on a closed ball `B_r(0)` inside a complete normed
space over any `OrderedRealField R`.
-/

namespace G2Proof

open OrderedRealField

/-- Complete normed space `(V, norm)` over an `OrderedRealField R`. -/
structure CompleteNormedSpace (R : Type) [F : OrderedRealField R] where
  V : Type
  zero : V
  add : V → V → V
  sub : V → V → V
  norm : V → R
  sub_self : ∀ x, sub x x = zero
  sub_zero : ∀ x, sub x zero = x
  norm_nonneg : ∀ x, F.le F.zero (norm x)
  norm_eq_zero_iff : ∀ x, norm x = F.zero ↔ x = zero
  norm_sub_symm : ∀ x y, norm (sub x y) = norm (sub y x)
  norm_triangle_sub : ∀ x y z, F.le (norm (sub x z)) (F.add (norm (sub x y)) (norm (sub y z)))
  norm_add_le : ∀ x y, F.le (norm (add x y)) (F.add (norm x) (norm y))
  cauchy_complete :
    ∀ u : Nat → V,
      (∀ eps, F.lt F.zero eps → ∃ N, ∀ m n, N ≤ m → N ≤ n → F.lt (norm (sub (u m) (u n))) eps) →
      ∃ w : V, ∀ eps, F.lt F.zero eps → ∃ N, ∀ n, N ≤ n → F.lt (norm (sub (u n) w)) eps

namespace Banach

variable {R : Type} [F : OrderedRealField R]

/-- Standard Picard iteration starting at `0`. -/
def picard (S : CompleteNormedSpace R) (map : S.V → S.V) : Nat → S.V
  | 0 => S.zero
  | n + 1 => map (picard S map n)

theorem norm_zero (S : CompleteNormedSpace R) : S.norm S.zero = F.zero :=
  (S.norm_eq_zero_iff S.zero).mpr rfl

theorem eq_of_norm_sub_eq_zero (S : CompleteNormedSpace R) {x y : S.V}
    (h : S.norm (S.sub x y) = F.zero) (h_sub_eq : ∀ a b, S.sub a b = S.zero → a = b) : x = y :=
  h_sub_eq x y ((S.norm_eq_zero_iff (S.sub x y)).mp h)

/-- Triangle inequality for norms from `norm_triangle_sub`: `norm x <= norm y + norm (x - y)`. -/
theorem norm_le_add_norm_sub (S : CompleteNormedSpace R) (x y : S.V) :
    F.le (S.norm x) (F.add (S.norm y) (S.norm (S.sub x y))) := by
  have h := S.norm_triangle_sub x y S.zero
  rw [S.sub_zero, S.sub_zero, F.add_comm] at h
  exact h

/-- **Banach Contraction Mapping Theorem on Closed Ball `B_r(0)`:**
Given `r >= 0`, `0 <= q < 1`, and a map `map : V -> V` preserving `{w | norm w <= r}`
with Lipschitz constant `q` on that ball, there exists a unique fixed point `w*`
in `{w | norm w <= r}`. -/
theorem exists_unique_fixed_point_closed_ball
    (S : CompleteNormedSpace R)
    (h_sub_zero_eq : ∀ a b, S.sub a b = S.zero → a = b)
    (map : S.V → S.V)
    (r q : R)
    (hr : F.le F.zero r)
    (hq0 : F.le F.zero q)
    (hq1 : F.lt q F.one)
    (h_self : ∀ w, F.le (S.norm w) r → F.le (S.norm (map w)) r)
    (h_lip : ∀ w1 w2, F.le (S.norm w1) r → F.le (S.norm w2) r →
      F.le (S.norm (S.sub (map w1) (map w2))) (F.mul q (S.norm (S.sub w1 w2)))) :
    ∃ w : S.V, F.le (S.norm w) r ∧ map w = w ∧
      (∀ w' : S.V, F.le (S.norm w') r → map w' = w' → w' = w) := by
  let u := picard S map
  have hu_ball : ∀ n, F.le (S.norm (u n)) r := by
    intro n
    induction n with
    | zero =>
      change F.le (S.norm S.zero) r
      rw [norm_zero S]
      exact hr
    | succ k ih =>
      exact h_self (u k) ih
  let d0 : R := S.norm (map S.zero)
  have hd0 : F.le F.zero d0 := S.norm_nonneg (map S.zero)
  have hu_step : ∀ n, F.le (S.norm (S.sub (u (n + 1)) (u n))) (F.mul (pow q n) d0) := by
    intro n
    induction n with
    | zero =>
      change F.le (S.norm (S.sub (map S.zero) S.zero)) (F.mul F.one d0)
      rw [S.sub_zero, F.one_mul]
      exact F.le_refl d0
    | succ k ih =>
      have h1 := h_lip (u (k + 1)) (u k) (hu_ball (k + 1)) (hu_ball k)
      have h2 := mul_le_mul_of_nonneg_left ih hq0
      rw [← F.mul_assoc] at h2
      exact F.le_trans h1 h2
  have h1mq_pos : F.lt F.zero (OrderedRealField.sub F.one q) := sub_pos_of_lt hq1
  have hu_tele : ∀ n m,
      F.le (F.mul (OrderedRealField.sub F.one q) (S.norm (S.sub (u (n + m)) (u n))))
           (F.mul (OrderedRealField.sub (pow q n) (pow q (n + m))) d0) := by
    intro n m
    induction m with
    | zero =>
      rw [Nat.add_zero, S.sub_self, norm_zero S, mul_zero, OrderedRealField.sub_self, zero_mul]
      exact F.le_refl _
    | succ k ih =>
      have htri := S.norm_triangle_sub (u (n + (k + 1))) (u (n + k)) (u n)
      have hmul := mul_le_mul_of_nonneg_left htri (le_of_lt h1mq_pos)
      rw [F.left_distrib] at hmul
      have hstep := mul_le_mul_of_nonneg_left (hu_step (n + k)) (le_of_lt h1mq_pos)
      have hsum := add_le_add hstep ih
      have hrhs_eq :
          F.add (F.mul (OrderedRealField.sub F.one q) (F.mul (pow q (n + k)) d0))
                (F.mul (OrderedRealField.sub (pow q n) (pow q (n + k))) d0)
          = F.mul (OrderedRealField.sub (pow q n) (pow q (n + (k + 1)))) d0 := by
        rw [← F.mul_assoc, ← right_distrib]
        congr 1
        rw [OrderedRealField.sub_mul, F.one_mul]
        have hpow_succ : F.mul q (pow q (n + k)) = pow q (n + (k + 1)) := by
          rw [Nat.add_succ]; rfl
        rw [hpow_succ]
        unfold OrderedRealField.sub
        rw [F.add_comm (F.add (pow q (n + k)) (F.neg (pow q (n + (k + 1))))) _]
        rw [F.add_assoc, ← F.add_assoc (F.neg (pow q (n + k))), F.add_left_neg, F.zero_add]
      rw [hrhs_eq] at hsum
      exact F.le_trans hmul hsum
  have hu_dist : ∀ n m,
      F.le (S.norm (S.sub (u (n + m)) (u n)))
           (OrderedRealField.div (F.mul (pow q n) d0) (OrderedRealField.sub F.one q)) := by
    intro n m
    have h1 := hu_tele n m
    have hsub_le : F.le (OrderedRealField.sub (pow q n) (pow q (n + m))) (pow q n) := by
      have h := sub_le_sub_left (pow_nonneg hq0 (n + m)) (pow q n)
      rw [OrderedRealField.sub_zero] at h
      exact h
    have h2 := F.le_trans h1 (mul_le_mul_of_nonneg_right hsub_le hd0)
    have h3 := mul_le_mul_of_nonneg_left h2 (le_of_lt (inv_pos h1mq_pos))
    rw [← F.mul_assoc, inv_mul_cancel (ne_of_gt h1mq_pos), F.one_mul] at h3
    rw [F.mul_comm] at h3
    exact h3
  have hu_cauchy :
      ∀ eps, F.lt F.zero eps → ∃ N, ∀ m n, N ≤ m → N ≤ n → F.lt (S.norm (S.sub (u m) (u n))) eps := by
    intro eps heps
    let scale := F.add d0 F.one
    have hscale_pos : F.lt F.zero scale := by
      have h := add_lt_add_right zero_lt_one d0
      rw [F.zero_add, F.add_comm] at h
      exact lt_of_le_of_lt hd0 h
    let target := OrderedRealField.div (F.mul eps (OrderedRealField.sub F.one q)) scale
    have htarget_pos : F.lt F.zero target := div_pos (mul_pos heps h1mq_pos) hscale_pos
    rcases pow_lt_of_lt_one hq0 hq1 htarget_pos with ⟨N, hN⟩
    refine ⟨N, ?_⟩
    have hbound : ∀ a b, N ≤ a → a ≤ b → F.lt (S.norm (S.sub (u b) (u a))) eps := by
      intro a b hNa hab
      let m := b - a
      have hb_eq : b = a + m := (Nat.add_sub_of_le hab).symm
      rw [hb_eq]
      have hdist := hu_dist a m
      have hqa_le : F.le (pow q a) (pow q N) := by
        let k := a - N
        have ha_eq : a = N + k := (Nat.add_sub_of_le hNa).symm
        rw [ha_eq, pow_add]
        have hqk_le : F.le (pow q k) F.one := by
          have := pow_mul_le_pow_mul hq0 (le_of_lt hq1) k
          have h1pow : pow (R := R) F.one k = F.one := by
            induction k with
            | zero => rfl
            | succ j ih => change F.mul F.one (pow F.one j) = F.one; rw [F.one_mul, ih]
          rw [h1pow] at this
          exact this
        have h := mul_le_mul_of_nonneg_left hqk_le (pow_nonneg hq0 N)
        rw [mul_one] at h
        exact h
      have hd0_lt : F.lt d0 scale := by
        have h := F.add_lt_add_left zero_lt_one d0
        rw [add_zero] at h
        exact h
      have hnum_lt : F.lt (F.mul (pow q a) d0) (F.mul eps (OrderedRealField.sub F.one q)) := by
        have h1 : F.le (F.mul (pow q a) d0) (F.mul (pow q N) scale) :=
          F.le_trans (mul_le_mul_of_nonneg_right hqa_le hd0)
                     (mul_le_mul_of_nonneg_left (le_of_lt hd0_lt) (pow_nonneg hq0 N))
        have h2 : F.lt (F.mul (pow q N) scale) (F.mul target scale) :=
          mul_lt_mul_of_pos_right hN hscale_pos
        have h3 : F.mul target scale = F.mul eps (OrderedRealField.sub F.one q) :=
          mul_div_cancel (ne_of_gt hscale_pos)
        rw [h3] at h2
        exact lt_of_le_of_lt h1 h2
      have hdiv_lt :
          F.lt (OrderedRealField.div (F.mul (pow q a) d0) (OrderedRealField.sub F.one q)) eps := by
        have h1 := mul_lt_mul_of_pos_right hnum_lt (inv_pos h1mq_pos)
        rw [F.mul_assoc eps, F.mul_inv_cancel _ (ne_of_gt h1mq_pos), mul_one] at h1
        exact h1
      exact lt_of_le_of_lt hdist hdiv_lt
    intro m n hNm hNn
    rcases Nat.le_total m n with hmn | hnm
    · rw [S.norm_sub_symm]
      exact hbound m n hNm hmn
    · exact hbound n m hNn hnm
  rcases S.cauchy_complete u hu_cauchy with ⟨w, hw_lim⟩
  have hw_ball : F.le (S.norm w) r := by
    apply le_of_sub_nonneg
    have hle0 : F.le (OrderedRealField.sub (S.norm w) r) F.zero := by
      apply le_zero_of_forall_pos_le
      intro eps heps
      rcases hw_lim eps heps with ⟨N, hN⟩
      have hN0 := hN N (Nat.le_refl N)
      rw [S.norm_sub_symm] at hN0
      have htri := norm_le_add_norm_sub S w (u N)
      have h1 : F.le (S.norm w) (F.add r eps) :=
        F.le_trans htri (add_le_add (hu_ball N) (le_of_lt hN0))
      have h2 := sub_le_sub_right h1 r
      rw [F.add_comm r eps, sub_add_cancel] at h2
      exact h2
    have h3 := neg_le_neg hle0
    have hneg0 : F.neg (R := R) F.zero = F.zero := neg_eq_of_add_eq_zero (F.zero_add F.zero)
    have hneg_sub : F.neg (OrderedRealField.sub (S.norm w) r) = OrderedRealField.sub r (S.norm w) := by
      apply neg_eq_of_add_eq_zero
      unfold OrderedRealField.sub
      rw [F.add_assoc, ← F.add_assoc (F.neg r), F.add_left_neg, F.zero_add, add_right_neg]
    rw [hneg0, hneg_sub] at h3
    exact h3
  have hw_fixed : map w = w := by
    have hnorm0 : S.norm (S.sub (map w) w) = F.zero := by
      apply F.le_antisymm _ (S.norm_nonneg _)
      apply le_zero_of_forall_pos_le
      intro eps heps
      have htwo : F.lt F.zero (ofNatR (R := R) 2) := by
        have h2q : ExactQ.zero <q ExactQ.ofNat 2 := by decide
        have := F.ofQ_lt h2q
        rw [F.ofQ_zero] at this
        exact this
      let half_eps := OrderedRealField.div eps (ofNatR 2)
      have hhalf_pos : F.lt F.zero half_eps := div_pos heps htwo
      rcases hw_lim half_eps hhalf_pos with ⟨N, hN⟩
      have h1 := S.norm_triangle_sub (map w) (u (N + 1)) w
      have h2 : F.le (S.norm (S.sub (map w) (u (N + 1)))) (F.mul q (S.norm (S.sub w (u N)))) :=
        h_lip w (u N) hw_ball (hu_ball N)
      rw [S.norm_sub_symm w (u N)] at h2
      have h3 : F.le (F.mul q (S.norm (S.sub (u N) w))) (S.norm (S.sub (u N) w)) := by
        have := mul_le_mul_of_nonneg_right (le_of_lt hq1) (S.norm_nonneg (S.sub (u N) w))
        rw [F.one_mul] at this
        exact this
      have h4 : F.le (S.norm (S.sub (map w) w))
                     (F.add (S.norm (S.sub (u N) w)) (S.norm (S.sub (u (N + 1)) w))) :=
        F.le_trans h1 (add_le_add_right (F.le_trans h2 h3) _)
      have h5 : F.le (F.add (S.norm (S.sub (u N) w)) (S.norm (S.sub (u (N + 1)) w)))
                     (F.add half_eps half_eps) :=
        add_le_add (le_of_lt (hN N (Nat.le_refl N))) (le_of_lt (hN (N + 1) (Nat.le_succ N)))
      have h2sum : F.add half_eps half_eps = eps := by
        have h2def : ofNatR (R := R) 2 = F.add F.one F.one := by
          rw [ofNatR_succ 1, ofNatR_succ 0, ofNatR_zero, F.zero_add]
        have h2eq : F.mul (ofNatR (R := R) 2) half_eps = eps := div_mul_cancel (ne_of_gt htwo)
        rw [h2def, right_distrib, F.one_mul] at h2eq
        exact h2eq
      rw [h2sum] at h5
      exact F.le_trans h4 h5
    exact h_sub_zero_eq (map w) w ((S.norm_eq_zero_iff _).mp hnorm0)
  refine ⟨w, hw_ball, hw_fixed, ?_⟩
  intro w' hw'_ball hw'_fixed
  have hlip := h_lip w' w hw'_ball hw_ball
  rw [hw'_fixed, hw_fixed] at hlip
  have hle0 : F.le (F.mul (OrderedRealField.sub F.one q) (S.norm (S.sub w' w))) F.zero := by
    rw [OrderedRealField.sub_mul, F.one_mul]
    have h2 : F.le (OrderedRealField.sub (S.norm (S.sub w' w)) (F.mul q (S.norm (S.sub w' w))))
                   (OrderedRealField.sub (F.mul q (S.norm (S.sub w' w))) (F.mul q (S.norm (S.sub w' w)))) :=
      sub_le_sub_right hlip _
    rw [OrderedRealField.sub_self] at h2
    exact h2
  have hd_le0 : F.le (S.norm (S.sub w' w)) F.zero := by
    have h1 := mul_le_mul_of_nonneg_left hle0 (le_of_lt (inv_pos h1mq_pos))
    rw [← F.mul_assoc, inv_mul_cancel (ne_of_gt h1mq_pos), F.one_mul, mul_zero] at h1
    exact h1
  have hd_eq0 : S.norm (S.sub w' w) = F.zero := F.le_antisymm hd_le0 (S.norm_nonneg _)
  exact h_sub_zero_eq w' w ((S.norm_eq_zero_iff _).mp hd_eq0)

end Banach
end G2Proof
