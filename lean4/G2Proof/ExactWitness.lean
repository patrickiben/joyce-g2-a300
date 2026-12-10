import G2Proof.ExactRat

/-!
# Clean-Room Exact Scalar Witness Verification at `a = 1/300` (`ExactWitness`)

Kernel-checked exact rational verification (`by decide`, zero `native_decide`,
zero `sorry`, zero floating point, zero archived-receipt padding `R9 = 0`) of:
1. Step 1 nonlinear Taylor constants (`c^2 > 107/9`, `GL^+(7)` `k^13` bound `< 15`,
   `tau2_ext_all <= beta^2`, `a0`, `b0`),
2. Step 2 far-region positivity relation `k_f^3 * (1 - 2 * delta_f) >= 1`,
3. Step 4 smooth zero-trial (`u_tilde = 0`, `W = 0`, `D_0 < 3/100000`) and Step 5
   plain-inverse scaling-box strict margins (`K_inf + K_half = K`),
4. Steps 6 to 14 four-summand core identities (`R9 = 0`), four-zone radial cover
   of `[1/300, 1/2]` and core chord endpoint containment `< 499/10000`, and global
   `kappa` assembly,
5. Step 15 Banach contraction gate at `r = 1/1250` (both at clean-room `H_3 = 15`
   and at conservative `H_3 = 1086141/40000`), and
6. Step 16 Stokes gauge-removal strict rational inequality.
-/

namespace G2Proof.Witness

open ExactQ

-- Bolt scale and chord scale (Section 2)
def a_scale : ExactQ := frac 1 300
def b_core  : ExactQ := frac 1 20
def s_chord : ExactQ := frac 1 12000

-- Step 1 & Step 2 exact rational operands (data/step02_jets_a300.dat, data/step01_03_summary_a300.json)
def c_val        : ExactQ := frac 3448027 1000000
def H3_val       : ExactQ := frac 15 1
def tau2_ext_all : ExactQ := frac 899253361 1000000000000000000
def beta_val     : ExactQ := frac 5997510687 200000000000000
def delta_far    : ExactQ := frac 516903937799 500000000000000000
def k_far        : ExactQ := frac 1000000689206201 1000000000000000
def lambda_coerc : ExactQ := frac 153 2

def a0_val       : ExactQ := frac 551684325997510687 160000000000000000
def b0_val       : ExactQ := frac 75 8

theorem c_sq_gt_gram2 : frac 107 9 <q ExactQ.sq c_val := by decide

theorem gl7_k13_lt_H3 :
    ExactQ.powRaw (frac 4618 27) 3 * ExactQ.powRaw (frac 50 49) 26 <q
    ExactQ.powRaw H3_val 6 := by
  decide

theorem beta_sq_ge_tau2 : tau2_ext_all ≤q ExactQ.sq beta_val := by decide

theorem k_far_positivity :
    ExactQ.one ≤q ExactQ.powRaw k_far 3 * (ExactQ.one - ExactQ.ofNat 2 * delta_far) := by
  decide

theorem a0_eq_formula : c_val + s_chord * H3_val * beta_val ≈q a0_val := by decide
theorem b0_eq_formula : frac 5 8 * H3_val ≈q b0_val := by decide

-- Step 4 smooth zero-trial (data/step04_trial_a300.dat)
def W_val  : ExactQ := frac 0 1
def D0_val : ExactQ := frac 3748444179309 125000000000000000

theorem D0_lt_beta_lt_cap :
    ExactQ.zero <q D0_val ∧ D0_val <q beta_val ∧ beta_val <q frac 3 100000 := by
  decide

-- Step 5 plain inverse scaling box & sum (data/step05_plain_a300.dat)
def s5_pt_bolt      : ExactQ := frac 1987206693543619 200000000000000
def s5_pt_annulus   : ExactQ := frac 599819403912723 62500000000000
def s5_pt_noncore   : ExactQ := frac 1427086021962359 200000000000000
def s5_pair_core    : ExactQ := frac 786124762670967 250000000000000
def s5_pair_noncore : ExactQ := frac 590279745902467 1000000000000000

def K_inf  : ExactQ := frac 4968016734309 500000000000
def K_half : ExactQ := frac 393062381421 125000000000
def K_val  : ExactQ := frac 6540266259993 500000000000

theorem step5_scaling_box_strict :
    s5_pt_bolt <q K_inf ∧ s5_pt_annulus <q K_inf ∧ s5_pt_noncore <q K_inf ∧
    s5_pair_core <q K_half ∧ s5_pair_noncore <q K_half := by
  decide

theorem K_eq_sum : K_inf + K_half ≈q K_val := by decide

-- Steps 6 to 14 four-summand core totals (R9 = 0) & four-zone assembly (data/step06_14_kappa_a300.dat)
def x_model_core       : ExactQ := frac 145140631452793 1000000000000
def price_core         : ExactQ := frac 30490304587291 1000000000000
def core_local_diff_pt : ExactQ := frac 260469382567 125000000000
def beta_ball_pt       : ExactQ := frac 102550101713 1000000000000

def pair_model_core    : ExactQ := frac 3843582975531 100000000000
def pair_ext_core      : ExactQ := frac 2915046142927 500000000000
def core_local_diff_pr : ExactQ := frac 1478552364491 250000000000
def beta_ball_pr       : ExactQ := frac 102550101713 500000000000

def pt_core   : ExactQ := frac 177817241202333 1000000000000
def pt_low    : ExactQ := frac 17509702679063 62500000000
def pt_adj    : ExactQ := frac 31895465732551 250000000000
def pt_far    : ExactQ := frac 10614398853157 125000000000

def pair_core : ExactQ := frac 25192615851277 500000000000
def pair_low  : ExactQ := frac 5134719834189 200000000000
def pair_adj  : ExactQ := frac 16936564967591 1000000000000
def pair_far  : ExactQ := frac 16469051978211 1000000000000

def global_local_base : ExactQ := frac 10563888951 7812500000
def singlet_cost      : ExactQ := frac 148257761891 1000000000000000
def global_local_id   : ExactQ := frac 135232604349 100000000000
def holder_column     : ExactQ := frac 392557350901 10000000000

def kappa_P   : ExactQ := frac 17509702679063 62500000000
def kappa_H   : ExactQ := frac 25192615851277 500000000000
def kappa_val : ExactQ := frac 82973200152763 250000000000

theorem four_zone_radial_cover :
    a_scale <q frac 498 10000 ∧
    frac 498 10000 <q frac 999 10000 ∧
    frac 999 10000 <q frac 144003 1000000 ∧
    frac 18 125 <q frac 144003 1000000 ∧
    frac 18 125 <q frac 1 2 ∧
    frac 999 10000 <q frac 120002 1000000 ∧
    frac 120002 1000000 <q frac 1 2 ∧
    frac 498 10000 + frac 1001 1000 * s_chord <q frac 499 10000 := by
  decide

theorem core_pt_exact_4sum :
    x_model_core + price_core + core_local_diff_pt + beta_ball_pt ≈q pt_core := by
  decide

theorem core_pr_exact_4sum :
    pair_model_core + pair_ext_core + core_local_diff_pr + beta_ball_pr ≈q pair_core := by
  decide

theorem zone_pt_supremum :
    pt_low ≈q kappa_P ∧ pt_core ≤q kappa_P ∧ pt_adj ≤q kappa_P ∧ pt_far ≤q kappa_P := by
  decide

theorem zone_pr_supremum :
    pair_core ≈q kappa_H ∧ pair_low ≤q kappa_H ∧ pair_adj ≤q kappa_H ∧ pair_far ≤q kappa_H := by
  decide

theorem global_local_prefix_valid :
    global_local_base + singlet_cost ≤q global_local_id := by
  decide

theorem kappa_assembly_exact :
    global_local_id + kappa_P + kappa_H ≈q kappa_val ∧ holder_column <q kappa_val := by
  decide

-- Step 15 Banach fixed-point witness at r = 1/1250
def r_val : ExactQ := frac 1 1250

def L_val      : ExactQ := W_val + K_val * D0_val
def L_expected : ExactQ := frac 24515822993401803705084837 62500000000000000000000000000

theorem L_eq_expected : L_val ≈q L_expected := by decide

-- Positivity-ball radius condition: r + s * beta < 1/100
def radius_lhs      : ExactQ := r_val + s_chord * beta_val
def radius_expected : ExactQ := frac 640001999170229 800000000000000000

theorem radius_eq_expected : radius_lhs ≈q radius_expected := by decide
theorem radius_strict_lt   : radius_lhs <q frac 1 100 := by decide

-- Self-map margin: r - L - (kappa/2) * (a0 + b0 * r) * r^2 > 0
def nonlinear_coeff : ExactQ := a0_val + b0_val * r_val
def selfmap_rhs     : ExactQ := L_val + ExactQ.div2 kappa_val * nonlinear_coeff * ExactQ.sq r_val
def selfmap_margin  : ExactQ := r_val - selfmap_rhs
def selfmap_margin_expected : ExactQ :=
  frac 5093772170879470562884200921819 125000000000000000000000000000000000

theorem selfmap_margin_eq_expected : selfmap_margin ≈q selfmap_margin_expected := by decide
theorem selfmap_margin_gt_display  : frac 40750177 1000000000000 <q selfmap_margin := by decide
theorem selfmap_strict             : selfmap_rhs <q r_val := by decide

-- Contraction slope: q = kappa * (a0 + b0 * r) * r < 1
def contraction_slope : ExactQ := kappa_val * nonlinear_coeff * r_val
def slope_expected    : ExactQ :=
  frac 45874581842316922026946125078181 50000000000000000000000000000000

theorem slope_eq_expected   : contraction_slope ≈q slope_expected := by decide
theorem slope_lt_display    : contraction_slope <q frac 917492 1000000 := by decide
theorem slope_strict_lt_one : contraction_slope <q ExactQ.one := by decide
theorem slope_nonneg        : ExactQ.zero ≤q contraction_slope := by decide
theorem r_pos               : ExactQ.zero <q r_val := by decide
theorem kappa_pos           : ExactQ.zero <q kappa_val := by decide
theorem K_nonneg            : ExactQ.zero ≤q K_val := by decide
theorem W_nonneg            : ExactQ.zero ≤q W_val := by decide
theorem D0_nonneg           : ExactQ.zero ≤q D0_val := by decide

-- Robustness check: Banach gate ALSO holds under conservative H3 = 1086141/40000
def H3_cons    : ExactQ := frac 1086141 40000
def nl_cons    : ExactQ := (c_val + s_chord * H3_cons * beta_val) + (frac 5 8 * H3_cons) * r_val

theorem conservative_H3_banach_holds :
    L_val + ExactQ.div2 kappa_val * nl_cons * ExactQ.sq r_val <q r_val ∧
    kappa_val * nl_cons * r_val <q ExactQ.one := by
  decide

-- Section 6 Stokes gauge-removal rational witness:
-- q3 = 1732/1000 < sqrt(3) and q2 = 1414/1000 < sqrt(2) imply r / (sqrt(2)*(sqrt(3) - r)) < 0.000327 < 1.
def q3_lower : ExactQ := frac 1732 1000
def q2_lower : ExactQ := frac 1414 1000

theorem q3_lower_pos : ExactQ.zero <q q3_lower := by decide
theorem q2_lower_pos : ExactQ.zero <q q2_lower := by decide
theorem q3_sq_lt_3   : ExactQ.sq q3_lower <q ExactQ.ofNat 3 := by decide
theorem q2_sq_lt_2   : ExactQ.sq q2_lower <q ExactQ.ofNat 2 := by decide
theorem r_lt_q3      : r_val <q q3_lower := by decide
theorem gauge_rational_strict : r_val <q q2_lower * (q3_lower - r_val) := by decide
theorem gauge_ratio_lt_327e6 :
    ExactQ.ofNat 1000000 * r_val <q ExactQ.ofNat 327 * (q2_lower * (q3_lower - r_val)) := by
  decide

end G2Proof.Witness
