import LCC19_Shut
import LCC19_p18NearFacts3
import LCC19_p18Later5
/-! What closes up at the moments Z together with its slope along the height; and which fields of a world that passes such moments do. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued)
open LCC15 (pt go_round Rd)
namespace Shut
variable {J Z : Set ℝ} {A z : ℝ} {f g : Event → ℝ}

/-- f closes up at the moments Z, and its slope along the height does -/
structure S1 (J Z : Set ℝ) (A : ℝ) (f : Event → ℝ) : Prop where
  o : Fine J Z A f
  d : ∀ e, e 0 ∈ J \ Z → DifferentiableAt ℝ f e
  s : Fine J Z A (D 1 f)
section rules
variable (oJ : IsOpen J) (ap : Apart J Z)
include oJ ap
lemma S1.add (hf : S1 J Z A f) (hg : S1 J Z A g) : S1 J Z A fun e => f e + g e where
  o := hf.o.add hg.o
  d e he := (hf.d e he).add (hg.d e he)
  s := (hf.s.add hg.s).congr oJ ap (fun e he => by unfold LCC2.D; rw [fderiv_fun_add (hf.d e he) (hg.d e he)]; rfl) ((hf.o.add hg.o).gl.D 1)
lemma S1.cmul (c : ℝ) (hf : S1 J Z A f) : S1 J Z A fun e => c * f e where
  o := hf.o.cmul c
  d e he := (hf.d e he).const_mul c
  s := (hf.s.cmul c).congr oJ ap (fun e he => by unfold LCC2.D; rw [fderiv_const_mul (hf.d e he)]; rfl) ((hf.o.cmul c).gl.D 1)
lemma S1.sub (hf : S1 J Z A f) (hg : S1 J Z A g) : S1 J Z A fun e => f e - g e where
  o := hf.o.sub hg.o
  d e he := (hf.d e he).sub (hg.d e he)
  s := (hf.s.sub hg.s).congr oJ ap (fun e he => by unfold LCC2.D; rw [fderiv_fun_sub (hf.d e he) (hg.d e he)]; rfl) ((hf.o.sub hg.o).gl.D 1)
lemma S1.mul (hf : S1 J Z A f) (hg : S1 J Z A g) : S1 J Z A fun e => f e * g e where
  o := hf.o.mul hg.o
  d e he := (hf.d e he).mul (hg.d e he)
  s := ((hf.s.mul hg.o).add (hf.o.mul hg.s)).congr oJ ap (fun e he => (LCC3.D_mul (hf.d e he) (hg.d e he) 1).trans (add_comm _ _)) ((hf.o.mul hg.o).gl.D 1)
lemma S1.div (hf : S1 J Z A f) (hg : S1 J Z A g) (cg : Cont J A g) (h : ∀ e, e 0 ∈ J → g e ≠ 0) : S1 J Z A fun e => f e / g e where
  o := hf.o.div cg h
  d e he := LCC13.Lim.dd_div (hf.d e he) (hg.d e he) (h e he.1)
  s := (((hf.s.mul hg.o).sub (hf.o.mul hg.s)).div (cg.pow 2) fun e he => pow_ne_zero 2 (h e he)).congr oJ ap (fun e he => LCC13.Lim.D_div (hf.d e he) (hg.d e he) (h e he.1) 1) ((hf.o.div cg h).gl.D 1)
lemma S1.log (hf : S1 J Z A f) (cf : Cont J A f) (h : ∀ e, e 0 ∈ J → f e ≠ 0) : S1 J Z A fun e => Real.log (f e) where
  o := (cf.log h).fine
  d e he := (hf.d e he).log (h e he.1)
  s := (hf.s.div cf h).congr oJ ap (fun e he => by
    have := ((hf.d e he).hasFDerivAt.log (h e he.1)).fderiv
    unfold LCC2.D; rw [this]; simp [div_eq_inv_mul]) ((cf.log h).gl.D 1)
lemma S1.sqrt (hf : S1 J Z A f) (cf : Cont J A f) (h : ∀ e, e 0 ∈ J → 0 < f e) : S1 J Z A fun e => √(f e) where
  o := cf.sqrt.fine
  d e he := (hf.d e he).sqrt (h e he.1).ne'
  s := (hf.s.div ((Cont.const 2).mul cf.sqrt) fun e he => mul_ne_zero two_ne_zero (Real.sqrt_pos.2 (h e he)).ne').congr oJ ap (fun e he => by
    have := ((hf.d e he).hasFDerivAt.sqrt (h e he.1).ne').fderiv
    unfold LCC2.D; rw [this]; simp [div_eq_inv_mul]) (cf.sqrt.gl.D 1)
lemma S1.congr (hg : S1 J Z A g) (h : ∀ e, e 0 ∈ J \ Z → f e = g e) (gl : Glued A f) : S1 J Z A f := by
  have n : ∀ e, e 0 ∈ J \ Z → f =ᶠ[𝓝 e] g := fun e he => (at_time ((open_off oJ ap).mem_nhds he)).mono fun u hu => h u hu
  exact ⟨hg.o.congr oJ ap h gl, fun e he => (hg.d e he).congr_of_eventuallyEq (n e he), hg.s.congr oJ ap (fun e he => by unfold LCC2.D; rw [(n e he).fderiv_eq]) (gl.D 1)⟩
lemma S1.pow3 (hf : S1 J Z A f) : S1 J Z A fun e => f e ^ 3 := ((hf.mul oJ ap (hf.mul oJ ap hf))).congr oJ ap (fun e _ => by ring) (hf.o.gl.map fun a => a ^ 3)
lemma S1.pow2 (hf : S1 J Z A f) : S1 J Z A fun e => f e ^ 2 := (hf.mul oJ ap hf).congr oJ ap (fun e _ => by ring) (hf.o.gl.map fun a => a ^ 2)
/-- nowhere steeper along the height than one number, near such a moment -/
theorem S1.steep (hA : 0 < A) (hz : z ∈ J) (h : S1 J Z A f) : ∃ L, 0 ≤ L ∧ ∀ᶠ s in 𝓝[≠] z, ∀ x y, |f (pt s x) - f (pt s y)| ≤ L * |x - y| := by
  obtain ⟨B, B0, b⟩ := h.s.bdd oJ ap hA hz
  refine ⟨B, B0, ?_⟩
  filter_upwards [b, near_off oJ ap hz] with s b hs x y
  have := convex_univ.norm_image_sub_le_of_norm_hasDerivWithin_le (f := fun x => f (pt s x)) (f' := fun x => D 1 f (pt s x)) (C := B) (fun u _ => (LCC15.Rate.d_x (h.d (pt s u) hs)).hasDerivWithinAt) (fun u _ => b u) (mem_univ y) (mem_univ x)
  simpa [Real.norm_eq_abs] using this
end rules
end Shut
end LCC19
