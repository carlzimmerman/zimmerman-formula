import LCC18_Carry
import LCC18_Wave2
import LCC18_NearFacts2
/-! THE WAVE'S EQUATION AS TWO THAT RUN: with P the beat times b^3 and V = psi'/r, P + b^2 V is carried one way and P - b^2 V the other, both at the pace of light; all else in their equations holds no slope of theirs. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC15.Rate (pt_t pt_x d_t d_x Fl' stay aa a0 a_c2 a_d a_sq)
open LCC18.Rate
open LCC18.NearF (rr zz uf r_pos r_c1 r_c2 b_c1 z_c1 u_c1)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}

/-- slopes in time and height may be taken in either order -/
lemma Run.swap {f : Event → ℝ} {e : Event} (h : ContDiffAt ℝ 2 f e) : D 0 (D 1 f) e = D 1 (D 0 f) e := by
  have s : IsSymmSndFDerivAt ℝ f e := h.isSymmSndFDerivAt (by simp)
  have d : DifferentiableAt ℝ (fderiv ℝ f) e := (h.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  have q : ∀ i j : Fin 4, D i (D j f) e = fderiv ℝ (fderiv ℝ f) e (Pi.single i 1) (Pi.single j 1) := fun i j => by
    show fderiv ℝ (fun z => fderiv ℝ f z (Pi.single j 1)) e (Pi.single i 1) = _
    rw [fderiv_clm_apply d (differentiableAt_const _)]; simp
  rw [q, q]; exact s _ _

section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S)
include oJ hA hK M F
/-- the beat's rate -/
theorem beat_dt {e : Event} (he : e 0 ∈ J) : D 0 (zz S) e = D 1 (fun z => S.N z * bb S z * uf S z) e / rr S e - 3 * S.N e * ss S e * zz S e := by
  have r0 := (r_pos M he).ne'
  have near : ∀ {z : Event}, z 0 ∈ J → on S z = rr S z * zz S z ∧ upw S z = S.N z * bb S z * uf S z := fun {z} hz => by
    have a := (a0 M hz).ne'; have b := (b0 M hz).ne'
    have q := a_sq M hz
    constructor
    · unfold on zz rr zs; rw [root_ab M F hz]; field_simp
    · unfold upw uf rr; rw [root_ab M F hz, q]; field_simp
  have ev : ∀ᶠ z in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have h := (h3 k w K J A S oJ hA hK M F e he).2.2
  have pd : (fun z => S.root z / S.N z * D 0 (wave S) z) =ᶠ[𝓝 e] fun z => rr S z * zz S z := by
    filter_upwards [ev] with z hz
    rw [← (near hz).1, wave_t oJ M F hz]; unfold on; have := (M.N.2 z hz).ne'; field_simp
  have ud : (fun z => S.N z * S.root z / S.h z 0 0 * D 1 (wave S) z) =ᶠ[𝓝 e] fun z => S.N z * bb S z * uf S z := by
    filter_upwards [ev] with z hz using (near hz).2
  have h' : D 0 (fun z => rr S z * zz S z) e = D 1 (fun z => S.N z * bb S z * uf S z) e := by
    have a : D 0 (fun z => S.root z / S.N z * D 0 (wave S) z) e = D 0 (fun z => rr S z * zz S z) e := congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 0 1)) pd.fderiv_eq
    have b : D 1 (fun z => S.N z * S.root z / S.h z 0 0 * D 1 (wave S) z) e = D 1 (fun z => S.N z * bb S z * uf S z) e := congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 1 1)) ud.fderiv_eq
    rw [← a, ← b]; exact h
  have r := r_dt oJ M F he
  rw [D_mul ((r_c1 M he).differentiableAt (by simp)) ((z_c1 M he).differentiableAt (by simp)) 0, show D 0 (rr S) e = 3 * S.N e * ss S e * rr S e from r] at h'
  rw [← h']; field_simp; ring
omit hA hK in
/-- the rate of psi's slope over r -/
theorem slope_dt {e : Event} (he : e 0 ∈ J) : D 0 (uf S) e = D 1 (fun z => S.N z * zz S z / bb S z ^ 3) e / rr S e - 3 * S.N e * ss S e * uf S e := by
  have r0 := (r_pos M he).ne'
  have ev : ∀ᶠ z in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have a : D 1 (wave S) =ᶠ[𝓝 e] fun z => rr S z * uf S z := by
    filter_upwards [ev] with z hz; have := (r_pos M hz).ne'; unfold uf; field_simp
  have b : D 0 (wave S) =ᶠ[𝓝 e] fun z => S.N z * zz S z / bb S z ^ 3 := by
    filter_upwards [ev] with z hz; have := (b0 M hz).ne'; rw [wave_t oJ M F hz]; unfold zz zs; field_simp
  have s := Run.swap (log_c2 oJ M he).2
  have a' : D 0 (D 1 (wave S)) e = D 0 (fun z => rr S z * uf S z) e := congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 0 1)) a.fderiv_eq
  have b' : D 1 (D 0 (wave S)) e = D 1 (fun z => S.N z * zz S z / bb S z ^ 3) e := congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 1 1)) b.fderiv_eq
  rw [a', b', D_mul ((r_c1 M he).differentiableAt (by simp)) ((u_c1 M he oJ).differentiableAt (by simp)) 0, show D 0 (rr S) e = 3 * S.N e * ss S e * rr S e from r_dt oJ M F he] at s
  rw [← s]; field_simp; ring
end eqs

/-! ### two functions of time and height that feed each other through their slopes -/
/-- WHAT RUNS: P_t = c b V_x + small, V_t = (c/b) P_x + small, both zero at t: P + b V and P - b V are small after a while -/
theorem run_two {P V Pt Vt Px Vx β βt βx c : ℝ → ℝ → ℝ} {A t s1 G1 G2 G3 : ℝ} (hA : 0 < A) (σ : ℝ) (hσ : |σ| = 1)
    (cP : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, ContinuousAt (fun q : ℝ × ℝ => P q.1 q.2) (s, x)) (cV : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, ContinuousAt (fun q : ℝ × ℝ => V q.1 q.2) (s, x)) (cb : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, ContinuousAt (fun q : ℝ × ℝ => β q.1 q.2) (s, x))
    (pP : ∀ s, |s - t| ≤ |s1 - t| → Function.Periodic (P s) A) (pV : ∀ s, |s - t| ≤ |s1 - t| → Function.Periodic (V s) A) (pb : ∀ s, |s - t| ≤ |s1 - t| → Function.Periodic (β s) A)
    (dPt : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (fun s => P s x) (Pt s x) s) (dVt : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (fun s => V s x) (Vt s x) s) (dbt : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (fun s => β s x) (βt s x) s)
    (dPx : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (P s) (Px s x) x) (dVx : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (V s) (Vx s x) x) (dbx : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (β s) (βx s x) x)
    (h1 : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, |Pt s x - c s x * β s x * Vx s x| ≤ G1) (h2 : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, |β s x * Vt s x - c s x * Px s x| ≤ G2) (h3 : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, |βt s x * V s x| + |c s x * βx s x * V s x| ≤ G3)
    (P0 : ∀ x, P t x = 0) (V0 : ∀ x, V t x = 0) (x : ℝ) : |P s1 x + σ * (β s1 x * V s1 x)| ≤ (G1 + G2 + G3) * |s1 - t| := by
  have σ2 : σ * σ = 1 := by have := abs_mul_abs_self σ; rw [hσ] at this; linarith
  refine LCC18.Later.carried (f := fun s x => P s x + σ * (β s x * V s x)) (fs := fun s x => Pt s x + σ * (βt s x * V s x + β s x * Vt s x)) (fx := fun s x => Px s x + σ * (βx s x * V s x + β s x * Vx s x)) (c := fun s x => σ * c s x) hA
    (fun s hs x => (cP s hs x).add (continuousAt_const.mul ((cb s hs x).mul (cV s hs x)))) (fun s hs x => by simp only [pP s hs x, pV s hs x, pb s hs x])
    (fun s hs x => (dPt s hs x).add (((dbt s hs x).mul (dVt s hs x)).const_mul σ)) (fun s hs x => (dPx s hs x).add (((dbx s hs x).mul (dVx s hs x)).const_mul σ))
    (fun s hs x => ?_) (fun x => by rw [P0, V0]; ring) x
  have e : Pt s x + σ * (βt s x * V s x + β s x * Vt s x) - σ * c s x * (Px s x + σ * (βx s x * V s x + β s x * Vx s x))
      = (Pt s x - c s x * β s x * Vx s x) + σ * (β s x * Vt s x - c s x * Px s x) + (σ * (βt s x * V s x) - c s x * βx s x * V s x) := by linear_combination -(c s x * (βx s x * V s x + β s x * Vx s x)) * σ2
  rw [e]
  have a := h1 s hs x; have b := h2 s hs x; have d := h3 s hs x
  have b' : |σ * (β s x * Vt s x - c s x * Px s x)| ≤ G2 := by rw [abs_mul, hσ, one_mul]; exact b
  have d' : |σ * (βt s x * V s x) - c s x * βx s x * V s x| ≤ G3 := (abs_sub _ _).trans (by rw [abs_mul, hσ, one_mul]; exact d)
  calc _ ≤ |Pt s x - c s x * β s x * Vx s x| + |σ * (β s x * Vt s x - c s x * Px s x)| + |σ * (βt s x * V s x) - c s x * βx s x * V s x| := (abs_add_le _ _).trans (add_le_add_left (abs_add_le _ _) _)
    _ ≤ _ := by linarith
end LCC18
