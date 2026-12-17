import Mathlib.Data.Real.Basic
import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

/-!
# The range in Theorem 1 after the probability calculation

The inputs are the squared sides normalised to sum to one, with z a largest
coordinate. The strict Heron inequality is the open shape disk. We start from
the two expressions for F in Section 2. The geometric interpretation,
probabilistic reduction and integration remain in the manuscript.
-/

namespace Enclosing

def disk (x y z : ℝ) : Prop :=
  0 < x ∧ 0 < y ∧ 0 < z ∧ x ≤ z ∧ y ≤ z ∧ x+y+z = 1 ∧
    1 < 4*(x*y+y*z+z*x)

noncomputable def value (x y z : ℝ) : ℝ :=
  if z ≤ 1/2 then 1/3 - (4*(x*y+y*z+z*x)-1)^2/(48*x*y*z)
  else z/2 + (x^2+y^2)/(6*z)

/-- Replace each coordinate x by 1−2x. The new pair products sum to D.
Their squared differences control the product of the three new coordinates. -/
private theorem central (x y z : ℝ) (hs : x+y+z = 1)
    (hd : 0 < 4*(x*y+y*z+z*x)-1) :
    (4*(x*y+y*z+z*x)-1)^2 ≤ 3*x*y*z ∧
    ((4*(x*y+y*z+z*x)-1)^2 = 3*x*y*z → x = y ∧ y = z) := by
  let a := 1-2*x
  let b := 1-2*y
  let c := 1-2*z
  let D := 4*(x*y+y*z+z*x)-1
  have hd' : 0 < D := hd
  have h1 : a+b+c = 1 := by dsimp [a,b,c]; linarith
  have h2 : a*b+b*c+c*a = D := by
    dsimp [a,b,c,D]; linarith
  have h3 : 8*x*y*z = D-a*b*c := by
    dsimp [D,a,b,c]; linarith
  have h4 : 3*a*b*c ≤ D^2 := by
    rw [← h2]
    have h := congrArg (fun t : ℝ => t * (a*b*c)) h1
    dsimp only at h
    nlinarith only [h, sq_nonneg (a*b-b*c), sq_nonneg (b*c-c*a), sq_nonneg (c*a-a*b)]
  have hid : 1-3*D = 2*((x-y)^2+(y-z)^2+(z-x)^2) := by
    dsimp [D]
    nlinarith only [congrArg (fun t : ℝ => t^2) hs]
  have h5 : 0 ≤ 1-3*D := by rw [hid]; positivity
  constructor
  · change D^2 ≤ 3*x*y*z
    nlinarith only [h3,h4,mul_nonneg hd'.le h5]
  · change D^2 = 3*x*y*z → _
    intro h
    have he : 1-3*D ≤ 0 := by
      by_contra! hp
      nlinarith only [h,h3,h4,mul_pos hd' hp]
    constructor <;> nlinarith only [hid,he,sq_nonneg (x-y),sq_nonneg (y-z),sq_nonneg (z-x)]

theorem bounds {x y z : ℝ} (h : disk x y z) :
    13/48 ≤ value x y z ∧ value x y z < 25/72 ∧
    (value x y z = 13/48 ↔ x = y ∧ y = z) := by
  obtain ⟨hx,hy,hz,_,_,hs,hd⟩ := h
  have hh : x^2+y^2+z^2 < 1/2 := by
    nlinarith only [hd, congrArg (fun t : ℝ => t^2) hs]
  have hxy : (1-z)^2 ≤ 2*(x^2+y^2) := by
    nlinarith only [congrArg (fun t : ℝ => t^2) (show x+y = 1-z by linarith), sq_nonneg (x-y)]
  refine ⟨?_,?_,?_,?_⟩
  · unfold value
    split
    · have h0 := (central x y z hs (by linarith)).1
      field_simp
      linarith
    · field_simp
      nlinarith [sq_nonneg (z-1/2)]
  · unfold value
    split
    · have hp : 0 < (4*(x*y+y*z+z*x)-1)^2 / (48*x*y*z) :=
        div_pos (pow_pos (by linarith) _) (by positivity)
      linarith
    · have hz' : z < 2/3 := by nlinarith [sq_nonneg (z-2/3)]
      have hp : 0 < (z-3/8)*(2/3-z) := mul_pos (by linarith) (by linarith)
      field_simp
      nlinarith
  · unfold value
    split
    · intro he
      apply (central x y z hs (by linarith)).2
      field_simp at he
      linarith
    · intro he
      field_simp at he
      exfalso
      nlinarith [sq_nonneg (z-1/2)]
  · rintro ⟨h1,h2⟩
    have h3 : z = 1/3 := by linarith
    rw [h1,h2,h3]
    norm_num [value]

/-- Every intermediate value occurs on the isosceles radius x=y=(1-z)/2.
Use polynomial equations so continuity at the seam needs no separate lemma. -/
theorem full_range (p : ℝ) :
    (∃ x y z, disk x y z ∧ value x y z = p) ↔ p ∈ Set.Ico (13/48 : ℝ) (25/72) := by
  constructor
  · rintro ⟨x,y,z,h,rfl⟩
    exact ⟨(bounds h).1,(bounds h).2.1⟩
  rintro ⟨hlo,hhi⟩
  have radial : ∀ z : ℝ, 1/3 ≤ z → z < 2/3 → disk ((1-z)/2) ((1-z)/2) z := by
    intro z hz hu
    have hp : 0 < z*(2-3*z) := mul_pos (by linarith) (by linarith)
    unfold disk
    refine ⟨?_,?_,?_,?_,?_,?_,?_⟩ <;> linarith
  by_cases hm : p ≤ 7/24
  · let g : ℝ → ℝ := fun z => (1/3-p)*12*(1-z)^2*z - (z*(2-3*z))^2
    have hc : Continuous g := by unfold g; fun_prop
    have he : 0 ∈ Set.Icc (g (1/3)) (g (1/2)) := by
      constructor <;> dsimp [g] <;> linarith
    obtain ⟨z,⟨hl,hu⟩,heq⟩ := intermediate_value_Icc
      (show (1/3 : ℝ) ≤ 1/2 by norm_num) hc.continuousOn he
    refine ⟨_,_,z,radial z hl (by linarith),?_⟩
    unfold value
    rw [if_pos hu]
    have ha : 0 < 1-z := by linarith
    have hz : 0 < z := by linarith
    dsimp [g] at heq
    field_simp
    linarith
  · let g : ℝ → ℝ := fun z => 6*z^2 + (1-z)^2 - 12*z*p
    have hc : Continuous g := by unfold g; fun_prop
    have he : 0 ∈ Set.Icc (g (1/2)) (g (2/3)) := by
      constructor <;> dsimp [g] <;> linarith
    obtain ⟨z,⟨hl,hu⟩,heq⟩ := intermediate_value_Icc
      (show (1/2 : ℝ) ≤ 2/3 by norm_num) hc.continuousOn he
    dsimp [g] at heq
    have h1 : 1/2 < z := hl.lt_of_ne (by intro h; rw [← h] at heq; linarith)
    have h2 : z < 2/3 := hu.lt_of_ne (by intro h; rw [h] at heq; linarith)
    refine ⟨_,_,z,radial z (by linarith) h2,?_⟩
    unfold value
    rw [if_neg (not_le.mpr h1)]
    have hz : 0 < z := by linarith
    field_simp
    linarith

end Enclosing
#print axioms Enclosing.bounds
#print axioms Enclosing.full_range
