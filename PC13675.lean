import Mathlib.Data.Finset.Max
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Topology.Algebra.InfiniteSum.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Supporting lemmas for the Stokes wave invariant disks.
Complex frequencies are represented by their two real coordinates.
Spectral finiteness and the bounds giving the scalar majorant
are inputs here. They require analysis of the water wave equations.
-/

namespace StokesDisk

def Sector (K : ℝ) (z : ℝ × ℝ) : Prop :=
  0 < z.1 ∧ |z.2| ≤ K * z.1

def weight (z : ℝ × ℝ) (p q : ℕ) : ℝ × ℝ :=
  ((p + (q : ℝ)) * z.1, ((p : ℝ) - q) * z.2)

/-- Higher monomials stay in the sector and have strictly larger growth. -/
theorem higher_weight {K : ℝ} {z : ℝ × ℝ} (hz : Sector K z)
    (p q : ℕ) (hn : 2 ≤ p + q) :
    Sector K (weight z p q) ∧ z.1 < (weight z p q).1 := by
  have h : (2 : ℝ) ≤ (p : ℝ) + q := by exact_mod_cast hn
  have hp := Nat.cast_nonneg (α := ℝ) p
  have hq := Nat.cast_nonneg (α := ℝ) q
  have h₁ : z.1 < ((p : ℝ) + q) * z.1 := by
    nlinarith [hz.1, mul_le_mul_of_nonneg_right h hz.1.le]
  refine ⟨⟨lt_trans hz.1 h₁, ?_⟩, h₁⟩
  change |((p : ℝ) - q) * z.2| ≤ K * (((p : ℝ) + q) * z.1)
  rw [abs_mul]
  calc
    _ ≤ ((p : ℝ) + q) * |z.2| :=
      mul_le_mul_of_nonneg_right (abs_le.mpr ⟨by linarith, by linarith⟩) (abs_nonneg _)
    _ ≤ ((p : ℝ) + q) * (K * z.1) := mul_le_mul_of_nonneg_left hz.2 (add_nonneg hp hq)
    _ = _ := by ring

/-- The finite set represents exactly the eigenvalues in the chosen sector. -/
theorem nonresonance (K : ℝ) (eigen : ℝ × ℝ → Prop) (s : Finset (ℝ × ℝ))
    (hs : s.Nonempty) (spec : ∀ z, z ∈ s ↔ eigen z ∧ Sector K z) :
    ∃ z ∈ s, ∀ p q : ℕ, 2 ≤ p + q → ¬ eigen (weight z p q) := by
  obtain ⟨z, hz, hmax⟩ := s.exists_max_image Prod.fst hs
  refine ⟨z, hz, ?_⟩
  intro p q hn he
  obtain ⟨hsec, hlt⟩ := higher_weight ((spec z).mp hz).2 p q hn
  exact (not_le_of_gt hlt) (hmax _ ((spec _).mpr ⟨he, hsec⟩))

/-- The transport denominator controls one derivative even near a frequency match. -/
theorem multiplier_bound (K a b ξ : ℝ) (ha : 1 ≤ a) (hb : |b| ≤ K * a) :
    1 + ξ ^ 2 ≤ (3 + 2 * K ^ 2) * (a ^ 2 + (b - ξ) ^ 2) := by
  have hs := pow_le_pow_left₀ (abs_nonneg b) hb 2
  rw [sq_abs] at hs
  nlinarith [sq_nonneg (2 * b - ξ), sq_nonneg (K * (b - ξ)), sq_nonneg (b - ξ)]

/-- The small Schur correction is invertible in any complete normed ring. -/
theorem schur_unit {R : Type*} [NormedRing R] [CompleteSpace R]
    (P : R) (a C : ℝ) (ha : 0 < a) (h : ‖P‖ * a ≤ C) (hc : C < a) :
    IsUnit (1 + P) := by
  rw [← sub_neg_eq_add]
  apply isUnit_one_sub_of_norm_lt_one
  rw [norm_neg]
  exact lt_of_mul_lt_mul_right (by simpa using h.trans_lt hc) ha.le

/-- Squaring the real matrix of coefficients of i gives the sign
opposite to squaring the complex sideband matrix. -/
theorem sideband_square (τ x y : ℝ) :
    let d := τ ^ 2 / 8 - 1 / 2
    let u := d * x - y / 2
    let v := x / 2 - d * y
    (-d * u + v / 2, -u / 2 + d * v) =
      (τ ^ 2 * (8 - τ ^ 2) / 64 * x, τ ^ 2 * (8 - τ ^ 2) / 64 * y) := by
  dsimp
  apply Prod.ext <;> dsimp <;> ring

theorem sideband_gap {τ : ℝ} (h : 3 / 2 ≤ τ) (h' : τ ≤ 2) :
    9 / 64 ≤ τ ^ 2 * (8 - τ ^ 2) / 64 := by
  have h₁ : 9 / 4 ≤ τ ^ 2 := by nlinarith
  have h₂ : 4 ≤ 8 - τ ^ 2 := by nlinarith
  nlinarith [mul_le_mul h₁ h₂ (by norm_num) (sq_nonneg τ)]

/-- A geometric majorant for the nonnegative degree sums.
Here f n incorporates a fixed positive parameter radius to the power n.
The initial term is bounded by r/2 and the nonlinear tail by the
geometric sum A s²/(1-s/R) evaluated at the preceding partial sum s. -/
theorem majorant_summable (f : ℕ → ℝ) (hf : ∀ n, 0 ≤ f n)
    {r R A : ℝ} (hr : 0 < r) (hR : 2 * r ≤ R) (ha : 0 ≤ A)
    (har : 4 * A * r ≤ 1)
    (step : ∀ n : ℕ, let s := ∑ i ∈ Finset.range n, f i
      s ≤ r → (∑ i ∈ Finset.range (n + 1), f i) ≤ r / 2 + A * s ^ 2 / (1 - s / R)) :
    Summable f := by
  apply summable_of_sum_range_le hf (c := r)
  intro n
  induction n with
  | zero => simpa using hr.le
  | succ n ih =>
    refine (step n ih).trans ?_
    let s := ∑ i ∈ Finset.range n, f i
    have hs : 0 ≤ s := Finset.sum_nonneg fun i _ => hf i
    have hd : 1 / 2 ≤ 1 - s / R := by
      have hb : s / R ≤ 1 / 2 := (div_le_iff₀ (by linarith : 0 < R)).mpr (by
        change s ≤ r at ih
        linarith)
      linarith
    have hb : A * s ^ 2 / (1 - s / R) ≤ r / 2 := by
      apply (div_le_iff₀ (by linarith : 0 < 1 - s / R)).mpr
      have hs₂ := pow_le_pow_left₀ hs ih 2
      nlinarith [mul_le_mul_of_nonneg_left hs₂ ha, mul_le_mul_of_nonneg_right har hr.le,
        mul_le_mul_of_nonneg_left hd hr.le]
    change r / 2 + A * s ^ 2 / (1 - s / R) ≤ r
    linarith

#print axioms higher_weight
#print axioms nonresonance
#print axioms multiplier_bound
#print axioms schur_unit
#print axioms sideband_square
#print axioms sideband_gap
#print axioms majorant_summable

end StokesDisk
