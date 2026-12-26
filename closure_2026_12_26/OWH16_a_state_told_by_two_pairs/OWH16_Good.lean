import OWH15_Deep
import OWH16_Statement
/-! OWH16, proofs, part 3: every sum over the slice is a finite one; functions of functions; the bending (W1). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH16
open OWH15

variable {Ω : Type} [MeasurableSpace Ω] {K : ℕ}

lemma good_pow {f : Ω → ℝ} (hf : Good f) (n : ℕ) : Good fun x => f x ^ n := by
  induction n with
  | zero => simpa using Good.const (Ω := Ω) 1
  | succ n ih => simpa only [pow_succ] using ih.mul hf

lemma good_cmul {f : Ω → ℝ} (c : ℝ) (hf : Good f) : Good fun x => c * f x := (Good.const c).mul hf

lemma good_sqrt {f : Ω → ℝ} (hf : Good f) : Good fun x => √(f x) := by
  obtain ⟨m, B, h⟩ := hf
  exact ⟨m.sqrt, √B, fun x => by rw [abs_of_nonneg (Real.sqrt_nonneg _)]; exact Real.sqrt_le_sqrt ((le_abs_self _).trans (h x))⟩

lemma good_sum {ι : Type} (s : Finset ι) {f : ι → Ω → ℝ} (h : ∀ i, Good (f i)) : Good fun x => ∑ i ∈ s, f i x := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using Good.const (Ω := Ω) 0
  | insert i s hi ih => simpa only [Finset.sum_insert hi] using (h i).add ih

/-- sums, products and powers of what is known to be good are good -/
macro "good" : tactic => `(tactic| repeat' first | assumption | exact Good.const _ | exact Slice.good _ _ | apply Good.sub | apply Good.add | apply good_pow | apply Good.neg | apply Good.mul)

namespace Shp
variable (S : Shape Ω)

lemma mulx (f g : S.Fn) (x : Ω) : ((f * g : S.Fn) : Ω → ℝ) x = (f : Ω → ℝ) x * (g : Ω → ℝ) x := rfl

/-- e^f -/
lemma exp (f : S.Fn) : ∃ g : S.Fn, (∀ x, (g : Ω → ℝ) x = Real.exp ((f : Ω → ℝ) x)) ∧ ∀ x, S.grad g x = Real.exp ((f : Ω → ℝ) x) • S.grad f x := by
  obtain ⟨B, h⟩ := S.bdd f
  exact S.comp f Real.exp Real.exp (-B) B (fun x => abs_le.1 (h x)) (fun t _ => Real.hasDerivAt_exp t) Real.continuous_exp.continuousOn

/-- log f, for f never near 0 -/
lemma log (f : S.Fn) (h : ∃ l > 0, ∀ x, l ≤ (f : Ω → ℝ) x) : ∃ g : S.Fn, (∀ x, (g : Ω → ℝ) x = Real.log ((f : Ω → ℝ) x)) ∧ ∀ x, S.grad g x = ((f : Ω → ℝ) x)⁻¹ • S.grad f x := by
  obtain ⟨l, l0, hl⟩ := h
  obtain ⟨B, hB⟩ := S.bdd f
  exact S.comp f Real.log (fun t => t⁻¹) l B (fun x => ⟨hl x, (abs_le.1 (hB x)).2⟩) (fun t ht => Real.hasDerivAt_log (l0.trans_le ht.1).ne') (continuousOn_id.inv₀ fun t ht => (l0.trans_le ht.1).ne')

/-- 1/f is good -/
lemma inv (f : S.Fn) (h : ∃ l > 0, ∀ x, l ≤ (f : Ω → ℝ) x) : Good fun x => ((f : Ω → ℝ) x)⁻¹ := by
  obtain ⟨l, l0, hl⟩ := h
  refine ⟨(S.meas f).inv, l⁻¹, fun x => ?_⟩
  have p := l0.trans_le (hl x)
  rw [abs_of_pos (inv_pos.2 p)]; exact inv_anti₀ l0 (hl x)
end Shp

variable {S : Shape Ω} {r : Rule} {G : Given S K}

lemma Held.pos (Z : Held S r G) (x : Ω) : 0 < (Z.phi : Ω → ℝ) x := by obtain ⟨l, l0, h⟩ := Z.low; exact l0.trans_le (h x)
lemma Held.iphi (Z : Held S r G) : Good fun x => ((Z.phi : Ω → ℝ) x)⁻¹ := Shp.inv S Z.phi Z.low
lemma Held.gphi (Z : Held S r G) : Good (Z.phi : Ω → ℝ) := S.good Z.phi

/-- the flux in the slice's own lengths -/
noncomputable def Held.p1 (Z : Held S r G) (x : Ω) : Vec := ((Z.phi : Ω → ℝ) x ^ 4)⁻¹ • Z.P x
lemma Held.fit (Z : Held S r G) (x : Ω) : Z.law.Fits (Z.F x) (Z.p1 x) := Z.fits x
lemma Held.gF (Z : Held S r G) : GoodV Z.F := ⟨Z.mF, Z.bF⟩
lemma Held.gp1 (Z : Held S r G) : GoodV Z.p1 := by
  refine ⟨((S.meas Z.phi).pow_const 4).inv.smul Z.mP, ?_⟩
  obtain ⟨B, hB⟩ := Z.bF
  refine ⟨Z.law.D0 + 2 * B, fun x => ?_⟩
  have e0 := norm_nonneg (Z.F x)
  have a := (Z.fit x).norm
  have s1 : Z.law.stp ‖Z.F x‖ ≤ Z.law.D0 + ‖Z.F x‖ := max_le (by linarith) ((div_le_self e0 (by linarith)).trans (by linarith [Z.law.hD]))
  have s2 : Z.law.eps * ‖Z.F x‖ ≤ ‖Z.F x‖ := by nlinarith [Z.law.h1]
  rw [disp_eq] at a
  linarith [hB x]
lemma Held.P_eq (Z : Held S r G) (x : Ω) : Z.P x = (Z.phi : Ω → ℝ) x ^ 4 • Z.p1 x := by
  have := Z.pos x
  rw [Held.p1, smul_smul, mul_inv_cancel₀ (by positivity), one_smul]
lemma Held.gP (Z : Held S r G) : GoodV Z.P := by
  have : Z.P = fun x => (Z.phi : Ω → ℝ) x ^ 4 • Z.p1 x := funext Z.P_eq
  rw [this]; exact GoodV.smul (good_pow Z.gphi 4) Z.gp1
lemma good_wt {L : Law} {F : Ω → Vec} (h : GoodV F) : Good fun x => L.wt ‖F x‖ := by
  obtain ⟨m, B, hB⟩ := h
  refine ⟨wt_meas L m.norm fun x => norm_nonneg _, L.wt B, fun x => ?_⟩
  have e0 := norm_nonneg (F x)
  rw [abs_of_nonneg (wt_nonneg L e0)]
  have := wt_sub_ge L e0 (hB x)
  have := mul_nonneg (disp_pos L e0).le (sub_nonneg.2 (hB x))
  linarith
lemma Held.gwt (Z : Held S r G) : Good fun x => Z.law.wt ‖Z.F x‖ := good_wt Z.gF

lemma gs (G : Given S K) : Good G.s := by
  obtain ⟨B, h⟩ := G.bdd; exact ⟨G.sm, B, fun x => by rw [abs_of_nonneg (G.hs x)]; exact (h x).2.1⟩
lemma gn (G : Given S K) (j : Fin K) : Good (G.n j) := by
  obtain ⟨B, h⟩ := G.bdd; exact ⟨G.nm j, B, fun x => by rw [abs_of_nonneg (G.hn j x)]; exact ((h x).2.2 j).1⟩
lemma gpj (G : Given S K) (j : Fin K) : Good (G.p j) := by
  obtain ⟨B, h⟩ := G.bdd; exact ⟨G.pm j, B, fun x => by rw [abs_of_nonneg (G.hp j x)]; exact ((h x).2.2 j).2⟩
lemma gR (S : Shape Ω) : Good S.R := ⟨S.Rmeas, S.Rbdd⟩

lemma Held.gT (Z : Held S r G) (j : Fin K) : Good fun x => G.m j ^ 2 + G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4 := by
  have i := Z.iphi
  have := gpj G j
  have e : (fun x => G.m j ^ 2 + G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4) = fun x => G.m j ^ 2 + G.p j x ^ 2 * (((Z.phi : Ω → ℝ) x)⁻¹) ^ 4 := by funext x; rw [inv_pow, div_eq_mul_inv]
  rw [e]; good
lemma Held.grho (Z : Held S r G) : Good fun x => G.rho ((Z.phi : Ω → ℝ) x) x := by
  refine good_sum _ fun j => ?_
  have i := Z.iphi
  have a := gn G j
  have b := good_sqrt (Z.gT j)
  have e : (fun x => G.n j x / (Z.phi : Ω → ℝ) x ^ 6 * √(G.m j ^ 2 + G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4)) = fun x => G.n j x * (((Z.phi : Ω → ℝ) x)⁻¹) ^ 6 * √(G.m j ^ 2 + G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4) := by
    funext x; rw [inv_pow, div_eq_mul_inv]
  rw [e]; exact (a.mul (good_pow i 6)).mul b
lemma Held.gstr (Z : Held S r G) : Good fun x => G.str ((Z.phi : Ω → ℝ) x) x := by
  refine good_sum _ fun j => ?_
  have i := Z.iphi
  have a := gn G j
  have b := good_sqrt (Z.gT j)
  have c : Good fun x => G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4 / √(G.m j ^ 2 + G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4) := by
    obtain ⟨m, B, hB⟩ := b
    refine ⟨(((G.pm j).pow_const 2).div ((S.meas Z.phi).pow_const 4)).div m, B, fun x => ?_⟩
    refine le_trans ?_ (hB x)
    have p := Z.pos x
    set q := G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4
    have q0 : 0 ≤ q := by positivity
    have w : 0 ≤ G.m j ^ 2 + q := by positivity
    rw [abs_of_nonneg (by positivity), abs_of_nonneg (Real.sqrt_nonneg _)]
    refine div_le_of_le_mul₀ (Real.sqrt_nonneg _) (Real.sqrt_nonneg _) ?_
    rw [Real.mul_self_sqrt w]; nlinarith [sq_nonneg (G.m j)]
  have e : (fun x => G.n j x / (Z.phi : Ω → ℝ) x ^ 6 * (G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4 / √(G.m j ^ 2 + G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4))) = fun x => G.n j x * (((Z.phi : Ω → ℝ) x)⁻¹) ^ 6 * (G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4 / √(G.m j ^ 2 + G.p j x ^ 2 / (Z.phi : Ω → ℝ) x ^ 4)) := by
    funext x; rw [inv_pow, div_eq_mul_inv]
  rw [e]; exact (a.mul (good_pow i 6)).mul c
lemma rho_nonneg (G : Given S K) {f : ℝ} (hf : 0 < f) (x : Ω) : 0 ≤ G.rho f x := Finset.sum_nonneg fun j _ => mul_nonneg (div_nonneg (G.hn j x) (by positivity)) (Real.sqrt_nonneg _)
lemma str_nonneg (G : Given S K) {f : ℝ} (hf : 0 < f) (x : Ω) : 0 ≤ G.str f x := Finset.sum_nonneg fun j _ => mul_nonneg (div_nonneg (G.hn j x) (by positivity)) (by positivity)

lemma Held.gA (Z : Held S r G) : Good fun x => ‖Z.bend x‖ ^ 2 := by
  obtain ⟨B, h⟩ := G.bdd; obtain ⟨C, h'⟩ := S.sbdd Z.X
  have : Good fun x => ‖Z.bend x‖ := ⟨(G.sigm.add (S.smeas Z.X)).norm, B + C, fun x => by rw [abs_norm]; exact (norm_add_le _ _).trans (add_le_add (h x).1 (h' x))⟩
  exact this.sq

lemma room_pos (h : S.vol ≠ 0) (Z : Held S r G) : 0 < room S Z.phi := by
  have p : ∀ x, 0 < (Z.phi : Ω → ℝ) x ^ 6 := fun x => by have := Z.pos x; positivity
  refine lt_of_le_of_ne (integral_nonneg fun x => (p x).le) fun e => h ?_
  have z := (integral_eq_zero_iff_of_nonneg (fun x => (p x).le) (good_pow Z.gphi 6).int).1 e.symm
  have : ∀ᵐ x ∂S.vol, False := z.mono fun x hx => (p x).ne' hx
  rwa [Filter.eventually_false_iff_eq_bot, ae_eq_bot] at this

/-- W1: the bending is one -/
theorem w1 : W1 := by
  intro Ω _ K S r G X Z
  let D : S.Vf := X.X - Z.X
  obtain ⟨B, h⟩ := G.bdd
  have ist : ∀ (V U : S.Vf), Integrable (fun x => ⟪G.sig x + S.strain V x, S.strain U x⟫) S.vol := fun V U => by
    obtain ⟨C, h1⟩ := S.sbdd V; obtain ⟨C', h2⟩ := S.sbdd U
    refine Integrable.of_bound ((G.sigm.add (S.smeas V)).inner (S.smeas U)).aestronglyMeasurable ((B + C) * C') (ae_of_all _ fun x => ?_)
    exact (abs_real_inner_le_norm _ _).trans (mul_le_mul ((norm_add_le _ _).trans (add_le_add (h x).1 (h1 x))) (h2 x) (norm_nonneg _) ((norm_nonneg _).trans ((norm_add_le _ _).trans (add_le_add (h x).1 (h1 x)))))
  have e := integral_sub (ist X.X D) (ist Z.X D)
  rw [X.momentum D, Z.momentum D, sub_self] at e
  have k : ∀ x, ⟪G.sig x + S.strain X.X x, S.strain D x⟫ - ⟪G.sig x + S.strain Z.X x, S.strain D x⟫ = ‖S.strain D x‖ ^ 2 := fun x => by
    rw [← inner_sub_left, ← real_inner_self_eq_norm_sq]; congr 1
    rw [show S.strain D x = S.strain X.X x - S.strain Z.X x by simp only [D, map_sub]; rfl]; abel
  simp only [k] at e
  obtain ⟨C, h1⟩ := S.sbdd D
  have g : Good fun x => ‖S.strain D x‖ := ⟨(S.smeas D).norm, C, fun x => by rw [abs_norm]; exact h1 x⟩
  rw [integral_eq_zero_iff_of_nonneg (fun x => sq_nonneg _) g.sq.int] at e
  filter_upwards [e] with x hx
  have : S.strain D x = 0 := norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 hx)
  rw [show S.strain D x = S.strain X.X x - S.strain Z.X x by simp only [D, map_sub]; rfl] at this
  show G.sig x + S.strain X.X x = G.sig x + S.strain Z.X x
  rw [sub_eq_zero.1 this]

end OWH16
