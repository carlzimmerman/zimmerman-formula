import LCC11_Glass
/-! A bit of matter that streams at a speed below light's: its part of the action as a function of the ripple's height, and its second order. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near emb)
open LCC9 (spread dir stiff carry calm door grad lap Fine)
open LCC10

/-- pace and length; where the bit stands without the ripple, in the state and in the glass; its speed; how far and how fast the ripple moves it -/
abbrev BW := (ℝ × ℝ) × Event × Event × (Fin 3 → ℝ) × Space × (Fin 3 → ℝ)
variable {k : ℕ}
noncomputable def standsE (q : BW × ℝ) : Event := q.1.2.1 + (q.2 * (q.1.1.1 ^ 2 * q.1.1.2)) • emb q.1.2.2.2.2.1
noncomputable def standsG (q : BW × ℝ) : Event := q.1.2.2.1 + (q.2 * q.1.1.1) • emb q.1.2.2.2.2.1
noncomputable def bN (S : Scene k) (G : Rip k) (q : BW × ℝ) : ℝ := S.N (standsE q) + q.2 * (q.1.1.2 * G.a (standsG q))
noncomputable def bh (S : Scene k) (G : Rip k) (q : BW × ℝ) (i m : Fin 3) : ℝ := S.h (standsE q) i m + q.2 * (q.1.1.1 ^ 2 * q.1.1.2) * G.s (standsG q) i m
noncomputable def bW (G : Rip k) (q : BW × ℝ) (i : Fin 3) : ℝ := q.1.2.2.2.1 i + q.2 * q.1.2.2.2.2.2 i + q.2 * (q.1.1.1 * q.1.1.2) * G.b (standsG q) i
/-- the clock's rate of the bit, and its cold charge's part -/
noncomputable def lamb (S : Scene k) (G : Rip k) (q : BW × ℝ) : ℝ := √(bN S G q ^ 2 - ∑ i, ∑ m, bh S G q i m * bW G q i * bW G q m)
noncomputable def ups (S : Scene k) (G : Rip k) (q : BW × ℝ) : ℝ := S.Y (standsE q) + q.2 * (q.1.1.1 * q.1.1.2) * G.u (standsG q)

variable {S : Scene k} {G : Rip k} {p : BW} {J : Set ℝ}
lemma standsE0 (p : BW) : standsE (p, 0) = p.2.1 := by simp [standsE]
lemma standsG0 (p : BW) : standsG (p, 0) = p.2.2.1 := by simp [standsG]
lemma standsE_cd : ContDiff ℝ ∞ standsE := by unfold standsE; fun_prop
lemma standsG_cd : ContDiff ℝ ∞ standsG := by unfold standsG; fun_prop
lemma cE {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : Event → E} (h : ContDiffAt ℝ ∞ F p.2.1) : ContDiffAt ℝ ∞ (fun q => F (standsE q)) (p, 0) :=
  ContDiffAt.comp (g := F) (f := standsE) _ (by rw [standsE0]; exact h) standsE_cd.contDiffAt
lemma cG {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : Event → E} (h : ContDiffAt ℝ ∞ F p.2.2.1) : ContDiffAt ℝ ∞ (fun q => F (standsG q)) (p, 0) :=
  ContDiffAt.comp (g := F) (f := standsG) _ (by rw [standsG0]; exact h) standsG_cd.contDiffAt
section
variable (Sm : Smooth J G) (hJ : p.2.2.1 0 ∈ J)
include Sm hJ
lemma bN_cd (hN : ContDiffAt ℝ ∞ S.N p.2.1) : ContDiffAt ℝ ∞ (bN S G) (p, 0) := (cE hN).add ((by fun_prop : ContDiffAt ℝ ∞ (fun q : BW × ℝ => q.2) (p, 0)).mul ((by fun_prop : ContDiffAt ℝ ∞ (fun q : BW × ℝ => q.1.1.2) (p, 0)).mul (cG (Sm.a _ hJ))))
lemma bh_cd (hh : ContDiffAt ℝ ∞ S.h p.2.1) (i m : Fin 3) : ContDiffAt ℝ ∞ (fun q => bh S G q i m) (p, 0) :=
  (cE (F := fun z => S.h z i m) (contDiffAt_pi.1 (contDiffAt_pi.1 hh i) m)).add ((by fun_prop : ContDiffAt ℝ ∞ (fun q : BW × ℝ => q.2 * (q.1.1.1 ^ 2 * q.1.1.2)) (p, 0)).mul (cG (F := fun z => G.s z i m) (contDiffAt_pi.1 (contDiffAt_pi.1 (Sm.s _ hJ) i) m)))
lemma bW_cd (i : Fin 3) : ContDiffAt ℝ ∞ (fun q => bW G q i) (p, 0) :=
  (by fun_prop : ContDiffAt ℝ ∞ (fun q : BW × ℝ => q.1.2.2.2.1 i + q.2 * q.1.2.2.2.2.2 i) (p, 0)).add ((by fun_prop : ContDiffAt ℝ ∞ (fun q : BW × ℝ => q.2 * (q.1.1.1 * q.1.1.2)) (p, 0)).mul (cG (F := fun z => G.b z i) ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (Sm.b _ hJ) i)))
lemma lamb_cd (hN : ContDiffAt ℝ ∞ S.N p.2.1) (hh : ContDiffAt ℝ ∞ S.h p.2.1) (pos : 0 < S.N p.2.1 ^ 2 - ∑ i, ∑ m, S.h p.2.1 i m * p.2.2.2.1 i * p.2.2.2.1 m) : ContDiffAt ℝ 2 (lamb S G) (p, 0) := by
  refine ((((bN_cd Sm hJ hN).pow 2).sub (ContDiffAt.sum fun i _ => ContDiffAt.sum fun m _ => ((bh_cd Sm hJ hh i m).mul (bW_cd Sm hJ i)).mul (bW_cd Sm hJ m))).sqrt ?_).of_le (by simp)
  have : 0 < bN S G (p, 0) ^ 2 - ∑ i, ∑ m, bh S G (p, 0) i m * bW G (p, 0) i * bW G (p, 0) m := by simp only [bN, bh, bW, standsE0]; simpa using pos
  exact this.ne'
lemma ups_cd (hY : ContDiffAt ℝ ∞ S.Y p.2.1) : ContDiffAt ℝ 2 (ups S G) (p, 0) :=
  ((cE hY).add ((by fun_prop : ContDiffAt ℝ ∞ (fun q : BW × ℝ => q.2 * (q.1.1.1 * q.1.1.2)) (p, 0)).mul (cG (Sm.u _ hJ)))).of_le (by simp)
end
/-- with no height nothing of the ripple is read -/
lemma lamb_zero (S : Scene k) (G G' : Rip k) (c : ℝ × ℝ) (e ζ : Event) (v : Fin 3 → ℝ) (x x' : Space) (y y' : Fin 3 → ℝ) : lamb S G ((c, e, ζ, v, x, y), 0) = lamb S G' ((c, e, ζ, v, x', y'), 0) := by
  simp only [lamb, bN, bh, bW, standsE0]; simp
lemma ups_zero (S : Scene k) (G G' : Rip k) (c : ℝ × ℝ) (e ζ : Event) (v : Fin 3 → ℝ) (x x' : Space) (y y' : Fin 3 → ℝ) : ups S G ((c, e, ζ, v, x, y), 0) = ups S G' ((c, e, ζ, v, x', y'), 0) := by
  simp only [ups, standsE0]; simp

/-- the second order of the bit, where the ripple's length is nothing -/
lemma sec_lamb (Sm : Smooth J G) {o f : ℝ} (of0 : o * f = 0) {z ζ : Event} (hJ : ζ 0 ∈ J) {v : Space} (hv : ‖v‖ < 1) (hN : ContDiffAt ℝ ∞ S.N z) (hh : ContDiffAt ℝ ∞ S.h z) (N1 : S.N z = 1) (h1 : S.h z = id3) (x y : Space) {A : ℝ}
    (hA : ∀ r : ℝ, f * G.a (ζ + (r * o) • emb x) = A) : sec (lamb S G) ((o, f), z, ζ, (fun i => v i), x, fun i => y i) = -heft v (y - A • v) := by
  have of2 : o ^ 2 * f = 0 := by rw [sq, mul_assoc, of0, mul_zero]
  have q1 : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]
  set q0 := 1 - ‖v‖ ^ 2 with hq0
  set s0 := √q0 with hs0
  have s1 : 0 < s0 := Real.sqrt_pos.2 q1
  have s2 : s0 ^ 2 = q0 := Real.sq_sqrt q1.le
  set B := A - ⟪v, y⟫ with hB
  set Dd := A ^ 2 - ‖y‖ ^ 2 with hD
  have pos : 0 < S.N z ^ 2 - ∑ i, ∑ m, S.h z i m * v i * v m := by
    rw [N1, h1, id3_sum, vec_sum]; linarith
  have e : ∀ r : ℝ, lamb S G (((o, f), z, ζ, (fun i => v i), x, fun i => y i), r) = √(q0 + 2 * r * B + r ^ 2 * Dd) := fun r => by
    unfold lamb; congr 1
    have a1 : standsE (((o, f), z, ζ, (fun i => v i), x, fun i => y i), r) = z := by simp only [standsE, of2, mul_zero, zero_smul, add_zero]
    have a2 : bN S G (((o, f), z, ζ, (fun i => v i), x, fun i => y i), r) = 1 + r * A := by simp only [bN, a1, N1]; rw [← hA r]; rfl
    have a3 : ∀ i m, bh S G (((o, f), z, ζ, (fun i => v i), x, fun i => y i), r) i m = id3 i m := fun i m => by simp only [bh, a1, h1, of2]; ring
    have a4 : ∀ i, bW G (((o, f), z, ζ, (fun i => v i), x, fun i => y i), r) i = (v + r • y) i := fun i => by simp only [bW, of0, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]; ring
    simp only [a2, a3, a4]
    rw [id3_sum, vec_sum, norm_add_sq_real, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, hq0, hB, hD]; ring
  have cQ : ContinuousAt (fun r : ℝ => √(q0 + 2 * r * B + r ^ 2 * Dd) + s0 + r * (B / s0)) 0 := by fun_prop
  refine (sec_eq (lamb_cd Sm hJ hN hh pos) (f := fun r => (Dd - B ^ 2 / q0) / (√(q0 + 2 * r * B + r ^ 2 * Dd) + s0 + r * (B / s0))) (d := B / s0) (continuousAt_const.div cQ ?_) ?_ ?_).1
  · simp; positivity
  · simp only [mul_zero, zero_mul, add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, ← hs0]
    have i1 : ‖y - A • v‖ ^ 2 = ‖y‖ ^ 2 - 2 * A * ⟪v, y⟫ + A ^ 2 * ‖v‖ ^ 2 := by rw [norm_sub_sq_real, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, real_inner_comm]; ring
    have i2 : ⟪v, y - A • v⟫ = ⟪v, y⟫ - A * ‖v‖ ^ 2 := by rw [inner_sub_right, real_inner_smul_right, real_inner_self_eq_norm_sq]
    have v2 : ‖v‖ ^ 2 = 1 - s0 ^ 2 := by rw [s2, hq0]; ring
    unfold heft
    rw [i1, i2, ← hq0, ← hs0, ← s2, v2, hB, hD]
    field_simp; ring
  · have p1 : ∀ᶠ r in 𝓝 (0 : ℝ), 0 < q0 + 2 * r * B + r ^ 2 * Dd ∧ 0 < √(q0 + 2 * r * B + r ^ 2 * Dd) + s0 + r * (B / s0) := by
      have c1 : ContinuousAt (fun r : ℝ => q0 + 2 * r * B + r ^ 2 * Dd) 0 := by fun_prop
      exact (continuousAt_const.eventually_lt c1 (by simpa using q1)).and (continuousAt_const.eventually_lt cQ (by simp; positivity))
    filter_upwards [p1.filter_mono nhdsWithin_le_nhds] with r ⟨a, c⟩
    rw [e, e]
    have t := Real.sq_sqrt a.le
    set T := √(q0 + 2 * r * B + r ^ 2 * Dd)
    simp only [mul_zero, zero_mul, add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, ← hs0]
    have key : (T - s0 - r * (B / s0)) * (T + s0 + r * (B / s0)) = r ^ 2 * (Dd - B ^ 2 / q0) := by
      have : (T - s0 - r * (B / s0)) * (T + s0 + r * (B / s0)) = T ^ 2 - s0 ^ 2 - 2 * r * B * (s0 / s0) - r ^ 2 * (B ^ 2 / s0 ^ 2) := by field_simp; ring
      rw [this, div_self s1.ne', t, s2]; ring
    have k2 : r ^ 2 * ((Dd - B ^ 2 / q0) / (T + s0 + r * (B / s0))) = T - s0 - r * (B / s0) := by rw [← mul_div_assoc, ← key, mul_div_assoc, div_self c.ne', mul_one]
    rw [k2]; ring
lemma sec_ups (Sm : Smooth J G) {o f : ℝ} (of0 : o * f = 0) {z ζ : Event} (hJ : ζ 0 ∈ J) (hY : ContDiffAt ℝ ∞ S.Y z) (v : Fin 3 → ℝ) (x : Space) (y : Fin 3 → ℝ) : sec (ups S G) ((o, f), z, ζ, v, x, y) = 0 := by
  have of2 : o ^ 2 * f = 0 := by rw [sq, mul_assoc, of0, mul_zero]
  exact (sec_eq (ups_cd Sm hJ hY) (f := fun _ => 0) (d := 0) continuousAt_const rfl (Eventually.of_forall fun r => by simp only [ups, standsE, of2, of0]; simp)).1
end LCC11
