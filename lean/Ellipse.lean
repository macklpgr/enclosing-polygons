import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Deterministic geometry for the ellipse probability. A point of the unit
circle is a complex number of norm one. No probabilistic assumptions.
The triples in the enclosure test are labelled counterclockwise. -/

namespace Ellipse
open Complex
open scoped ComplexConjugate

noncomputable def cross (a b : ℂ) : ℝ := a.re * b.im - a.im * b.re

private theorem unit_conj (a : ℂ) (ha : ‖a‖ = 1) : a * conj a = 1 := by
  rw [mul_conj, normSq_eq_norm_sq, ha]
  norm_num

private theorem symmetric (a b c : ℂ) (ha : ‖a‖ = 1) (hb : ‖b‖ = 1)
    (hc : ‖c‖ = 1) :
    a*b*c * conj (a+b+c) = a*b + a*c + b*c := by
  rw [map_add, map_add]
  linear_combination b*c * unit_conj a ha + a*c * unit_conj b hb + a*b * unit_conj c hc

/-- The second Fourier coefficient of a balanced triple has a prescribed
modulus. In particular this works with its barycentric weights. -/
theorem harmonic (a b c : ℂ) (ha : ‖a‖ = 1) (hb : ‖b‖ = 1) (hc : ‖c‖ = 1)
    (p q r : ℝ) (hs : p+q+r=1) (hz : p*a+q*b+r*c=0) :
    ‖p*a^2+q*b^2+r*c^2‖ = ‖a+b+c‖ := by
  have hs' : (p : ℂ)+q+r=1 := by exact_mod_cast hs
  have hc' := congrArg (conj : ℂ → ℂ) hz
  simp only [map_add, map_mul, map_zero, Complex.conj_ofReal] at hc'
  have h : p*a^2+q*b^2+r*c^2 = -(a*b*c * conj (a+b+c)) := by
    rw [symmetric a b c ha hb hc]
    linear_combination (a+b+c) * hz + a*b*c * hc' -
      (a*b+a*c+b*c) * hs' - p*b*c * unit_conj a ha -
      q*a*c * unit_conj b hb - r*a*b * unit_conj c hc
  rw [h, norm_neg, norm_mul, norm_mul, norm_mul, ha, hb, hc, Complex.norm_conj]
  simp

/-- With product one and sum Z, every additional unit triple with that
product and sum has first entry among a,b,c. -/
theorem same_roots (a b c x y z : ℂ) (ha : ‖a‖=1) (hb : ‖b‖=1) (hc : ‖c‖=1)
    (hx : ‖x‖=1) (hy : ‖y‖=1) (hz : ‖z‖=1)
    (hp : a*b*c=1) (hp' : x*y*z=1) (hs : x+y+z=a+b+c) :
    x=a ∨ x=b ∨ x=c := by
  have h₁ := symmetric a b c ha hb hc
  have h₂ := symmetric x y z hx hy hz
  rw [hp] at h₁
  rw [hp',hs,h₁] at h₂
  have h : (x-a)*(x-b)*(x-c) = 0 := by
    linear_combination x^2 * hs + x * h₂ + hp' - hp
  simpa only [mul_eq_zero, sub_eq_zero, or_assoc] using h

private theorem gap (a b c x y z : ℝ) (ha : a*a+x*x=1) (hb : b*b+y*y=1)
    (hc : c*c+z*z=1) :
    (b*z-y*c+(c*x-z*a)+(a*y-x*b)) * (1-((a+b+c)*(a+b+c)+(x+y+z)*(x+y+z))) =
      4*(b*z-y*c)*(c*x-z*a)*(a*y-x*b) := by
  linear_combination
    (-a*y+a*z+b*x+4*b*y*z^2-2*b*y+b*z-c*x-4*c*y^2*z-c*y+2*c*z)*ha +
    (-4*a*x*z^2+2*a*x-a*y-a*z+b*x-b*z+4*c*x^2*z+c*x+c*y-2*c*z)*hb +
    (4*a*x*y^2-2*a*x+a*y+a*z-4*b*x^2*y-b*x+2*b*y-b*z-c*x+c*y)*hc

private theorem triangle (a b c : ℂ) (ha : ‖a‖=1) (hb : ‖b‖=1) (hc : ‖c‖=1) :
    |cross b c| ≤ |cross c a| + |cross a b| := by
  have h : cross b c * a = -(cross c a * b + cross a b * c) := by
    apply Complex.ext <;> simp [cross] <;> ring
  have h' := norm_add_le ((cross c a : ℂ) * b) ((cross a b : ℂ) * c)
  rw [← norm_neg, ← h] at h'
  simpa only [norm_mul, ha, hb, hc, Complex.norm_real, Real.norm_eq_abs, mul_one] using h'

private theorem positive (p q r : ℝ) (hs : 0 < p+q+r) (hm : 0 < p*q*r)
    (hq : |q| ≤ |r| + |p|) (hr : |r| ≤ |p| + |q|) : 0 < p := by
  by_contra! h
  rcases lt_or_eq_of_le h with hp|hp
  · have hqr : q*r < 0 := by
      by_contra! h'
      exact (not_lt_of_ge (by simpa only [mul_assoc] using mul_nonpos_of_nonpos_of_nonneg hp.le h')) hm
    rcases mul_neg_iff.mp hqr with ⟨h₁,h₂⟩|⟨h₁,h₂⟩
    · rw [abs_of_pos h₁, abs_of_neg h₂, abs_of_neg hp] at hq
      linarith
    · rw [abs_of_pos h₂, abs_of_neg h₁, abs_of_neg hp] at hr
      linarith
  · simp [hp] at hm

/-- For a positively oriented unit triple, the open disk in the sum
coordinate corresponds exactly to strict enclosure by the three directions.
The three signed minors are the unnormalised barycentric coordinates. -/
theorem enclosure (a b c : ℂ) (ha : ‖a‖=1) (hb : ‖b‖=1) (hc : ‖c‖=1)
    (ho : 0 < cross b c + cross c a + cross a b) :
    ‖a+b+c‖ < 1 ↔ 0 < cross b c ∧ 0 < cross c a ∧ 0 < cross a b := by
  have sq (u : ℂ) (hu : ‖u‖=1) : u.re*u.re+u.im*u.im=1 := by
    rw [← normSq_apply, normSq_eq_norm_sq, hu, one_pow]
  have h : (cross b c + cross c a + cross a b)*(1-‖a+b+c‖^2) =
      4*(cross b c * cross c a * cross a b) := by
    rw [← normSq_eq_norm_sq, normSq_apply]
    simp only [cross, add_re, add_im]
    rw [gap _ _ _ _ _ _ (sq a ha) (sq b hb) (sq c hc)]
    ring
  constructor
  · intro hlt
    have h₁ := triangle a b c ha hb hc
    have h₂ := triangle b c a hb hc ha
    have h₃ := triangle c a b hc ha hb
    have ht : 0 < 1-‖a+b+c‖^2 := by nlinarith [norm_nonneg (a+b+c)]
    have hm : 0 < cross b c * cross c a * cross a b := by linarith [mul_pos ho ht]
    exact ⟨positive _ _ _ ho hm h₂ h₃,
      positive _ _ _ (by linarith) (by linarith) h₃ h₁,
      positive _ _ _ (by linarith) (by linarith) h₁ h₂⟩
  · rintro ⟨hp,hq,hr⟩
    have ht : 0 < 1-‖a+b+c‖^2 := by
      apply pos_of_mul_pos_right _ ho.le
      rw [h]
      exact mul_pos (by norm_num) (mul_pos (mul_pos hp hq) hr)
    nlinarith

end Ellipse
#print axioms Ellipse.harmonic
#print axioms Ellipse.same_roots
#print axioms Ellipse.enclosure

#check Ellipse.harmonic
#check Ellipse.same_roots
#check Ellipse.enclosure
