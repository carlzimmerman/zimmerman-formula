import LCC15_NearFacts2
/-! Matter is nowhere crowded, at all times near one moment: the energy's equation against tests. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued)
open NearF
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
set_option linter.unusedSectionVars false

namespace NearF
lemma Rd_by (hA : 0 ≤ A) {f φ : ℝ → ℝ} (hf : Continuous f) (hφ : Continuous φ) {c : ℝ} (h : ∀ x, f x ≤ c * φ x) : Rd A f ≤ c * Rd A φ := by
  rw [← Rd_mul]; exact Rd_mono hA hf (hφ.const_mul c) h
lemma Ws_nonneg (c : Par) {d : ℝ} (hd : 0 < d) (p : ℝ) : 0 ≤ Ws c d p := by rw [Aux.Ws_eq c hd]; exact add_nonneg (LCC9.W_nonneg _ _) (LCC9.W_nonneg _ _)
/-- b/r times the slope of log b -/
noncomputable def bend1 (S : Story k) (e : Event) : ℝ := Rate.bb S e / rr S e * D 1 (lb S) e
/-- the volume times what expansion and Lambda leave -/
noncomputable def pull1 (w : Law) (S : Story k) (e : Event) : ℝ := rr S e * Rate.bb S e ^ 3 * (S.grow e ^ 2 / 3 - w.Lam)
end NearF

section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J)
include oJ hA hK M F ht
/-- matter is nowhere crowded, at all times near t -/
theorem near_dens : ∃ R, 0 ≤ R ∧ ∀ᶠ s in 𝓝 t, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => Km K j q * φ (LX S j s q)) ≤ R * Rd A φ := by
  have g1 : Glued A (D 1 (lb S)) := (g_lb M).D 1
  have gb : Glued A (bend1 S) := ((g_b M).pair (g_r M) fun a b => a / b).pair g1 fun a b => a * b
  have gp : Glued A (pull1 w S) := ((g_r M).pair (g_b M) fun a b => a * b ^ 3).pair (glue_grow M) fun a b => a * (b ^ 2 / 3 - w.Lam)
  have cb : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 (bend1 S) e := fun e he => ((b_c1 M he).div (r_c1 M he) (r_pos M he).ne').mul (D_c1 (lb_c2 M he) 1)
  have cp : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 (pull1 w S) e := fun e he => ((r_c1 M he).mul ((b_c1 M he).pow 3)).mul ((((grow_c1 M he).pow 2).div_const 3).sub contDiffAt_const)
  obtain ⟨B1, p1, h1⟩ := bdd_ev (f := D 1 (bend1 S)) (t := t) hA (fun e he => D_ca (cb e (by rwa [he])) 1) (gb.D 1)
  obtain ⟨B2, p2, h2⟩ := bdd_ev (f := fun e => bend1 S e * D 1 (lb S) e) (t := t) hA (fun e he => (cb e (by rwa [he])).continuousAt.mul (D_c1 (lb_c2 M (by rwa [he])) 1).continuousAt) (gb.pair g1 fun a b => a * b)
  obtain ⟨B3, p3, h3⟩ := bdd_ev (f := pull1 w S) (t := t) hA (fun e he => (cp e (by rwa [he])).continuousAt) gp
  have G := w.c.hG; have pi := Real.pi_pos
  have c0 : 0 < 16 * Real.pi * w.c.G := by positivity
  refine ⟨(4 * B1 + 2 * B2 + 2 * B3) / (16 * Real.pi * w.c.G), by positivity, ?_⟩
  filter_upwards [h1, h2, h3, oJ.mem_nhds ht] with s h1 h2 h3 hs φ φ' h pos
  have E := flat_energy oJ hA hK M F hs h
  have Z := slc oJ hA hK M F hs
  have cφ := h.cont; have cφ' := h.c
  have T := tst_ev (f := bend1 S) cb gb hs
  have cr := Z.r.1; have cLB := Z.B.cont; have cQ := Z.Q.1; have cP := Z.P.1
  have cLb : Continuous (Lb S s) := by rw [← funext Z.b.2]; exact cLB.rexp
  have cg1 : Continuous fun x => D 1 (lb S) (pt s x) := along fun _ => (D_c1 (lb_c2 M hs) 1).continuousAt
  have b0 := Z.b.1; have r0 := Z.r.2.2
  have d0 := w.pos (S.F.mu (pt s 0))
  have cW : Continuous fun x => Ws w.c (w.thr (S.F.mu (pt s 0))) (LP S s x / Lb S s x ^ 2) := (Ws_cont w.c d0).comp (cP.div (cLb.pow 2) fun x => (pow_pos (b0 x) 2).ne')
  -- the left side, summed by parts
  have L : Rd A (fun x => Lb S s x / Lr S s x * (4 * φ' x * deriv (LB S s) x + 2 * φ x * deriv (LB S s) x ^ 2))
      = -4 * Rd A (fun x => φ x * D 1 (bend1 S) (pt s x)) + 2 * Rd A fun x => φ x * (bend1 S (pt s x) * D 1 (lb S) (pt s x)) := by
    have P := Rd_parts h T
    rw [show ∀ u v : ℝ, -4 * u + 2 * v = 4 * (-u) + 2 * v from fun u v => by ring, ← P, ← Rd_mul, ← Rd_mul,
      ← Rd_add (f := fun x => 4 * (φ' x * bend1 S (pt s x))) (g := fun x => 2 * (φ x * (bend1 S (pt s x) * D 1 (lb S) (pt s x)))) ((cφ'.mul T.cont).const_mul 4) ((cφ.mul (T.cont.mul cg1)).const_mul 2)]
    refine Rd_congr fun x => ?_
    rw [dB M hs]
    show Lb S s x / Lr S s x * _ = 4 * (φ' x * (Lb S s x / Lr S s x * D 1 (lb S) (pt s x))) + 2 * (φ x * (Lb S s x / Lr S s x * D 1 (lb S) (pt s x) * D 1 (lb S) (pt s x)))
    ring
  have i1 : -Rd A (fun x => φ x * D 1 (bend1 S) (pt s x)) ≤ B1 * Rd A φ := by
    rw [← Rd_neg]
    refine Rd_by hA.le ?_ cφ fun x => ?_
    · exact (cφ.mul T.c).neg
    have := (abs_le.1 (h1 x)).1; nlinarith [mul_nonneg (pos x) (by linarith : 0 ≤ B1 + D 1 (bend1 S) (pt s x))]
  have i2 : Rd A (fun x => φ x * (bend1 S (pt s x) * D 1 (lb S) (pt s x))) ≤ B2 * Rd A φ :=
    Rd_by hA.le (cφ.mul (T.cont.mul cg1)) cφ fun x => by
      rw [mul_comm]; exact mul_le_mul_of_nonneg_right (abs_le.1 (h2 x)).2 (pos x)
  have i3 : -Rd A (fun x => Lr S s x * φ x * (6 * LQ S s x ^ 2 / Lb S s x ^ 3 - 2 * (Lk S s ^ 2 / 3 - w.Lam) * Lb S s x ^ 3 + 16 * Real.pi * w.c.G * Lb S s x ^ 3 * Ws w.c (w.thr (S.F.mu (pt s 0))) (LP S s x / Lb S s x ^ 2))) ≤ 2 * B3 * Rd A φ := by
    rw [← Rd_neg]
    refine Rd_by hA.le ?_ cφ fun x => ?_
    · exact ((cr.mul cφ).mul (((((cQ.pow 2).const_mul 6).div (cLb.pow 3) fun x => (pow_pos (b0 x) 3).ne').sub ((cLb.pow 3).const_mul _)).add (((cLb.pow 3).const_mul _).mul cW))).neg
    have q := (abs_le.1 (h3 x)).2
    have q' : Lr S s x * Lb S s x ^ 3 * (Lk S s ^ 2 / 3 - w.Lam) ≤ B3 := by rw [← grow_one oJ hA hK M hs (e := pt s x) rfl]; exact q
    have a := mul_le_mul_of_nonneg_left q' (pos x)
    have b1 := b0 x; have r1 := r0 x
    have n1 : 0 ≤ Lr S s x * φ x * (6 * LQ S s x ^ 2 / Lb S s x ^ 3) := mul_nonneg (mul_nonneg r1.le (pos x)) (by positivity)
    have n2 : 0 ≤ Lr S s x * φ x * (16 * Real.pi * w.c.G * Lb S s x ^ 3 * Ws w.c (w.thr (S.F.mu (pt s 0))) (LP S s x / Lb S s x ^ 2)) :=
      mul_nonneg (mul_nonneg r1.le (pos x)) (mul_nonneg (by positivity) (Ws_nonneg w.c d0 _))
    linarith
  -- energy is at least rest mass
  have i4 : ∑ j, Rd A (fun q => Km K j q * φ (LX S j s q)) ≤ ∑ j, Rd A fun q => Km K j q * Lg S j s q * φ (LX S j s q) := Finset.sum_le_sum fun j _ => by
    obtain ⟨cK, _, K0, _⟩ := stuff_flat hK j
    have cX := (Z.X j).1; have cw := (Z.w j).1
    have cg : Continuous (Lg S j s) := (continuous_const.add ((cw.pow 2).div ((cLb.comp cX).pow 2) fun q => (pow_pos (b0 _) 2).ne')).sqrt
    refine Rd_mono hA.le (cK.mul (cφ.comp cX)) ((cK.mul cg).mul (cφ.comp cX)) fun q => ?_
    have g1 : 1 ≤ Lg S j s q := Real.one_le_sqrt.2 (le_add_of_nonneg_right (by positivity))
    exact mul_le_mul_of_nonneg_right (le_mul_of_one_le_right (K0 q) g1) (pos _)
  rw [L] at E
  rw [div_mul_eq_mul_div, le_div_iff₀ c0]
  have := mul_le_mul_of_nonneg_left i4 c0.le
  linarith
end eqs
end LCC15
