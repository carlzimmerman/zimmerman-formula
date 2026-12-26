import LCC10_Dens
import LCC10_Taylor
import LCC9_Small
/-! The action at one event as a function of the ripple's height r and length l, of the fields at rest there and of the ripple's values and slopes there; and its second order in r. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube)

/-- fields at rest at a place: N, its slopes, h, its slopes, Y, its slopes, P -/
abbrev HV := ℝ × (Fin 3 → ℝ) × Shape × (Fin 3 → Shape) × ℝ × (Fin 3 → ℝ) × (Fin 3 → ℝ)
/-- a ripple at an event: a, its slopes, b, its slopes, s, its time slope, its slopes, u, its slopes, p -/
abbrev JV := ℝ × (Fin 3 → ℝ) × (Fin 3 → ℝ) × Shape × Shape × Shape × (Fin 3 → Shape) × ℝ × (Fin 3 → ℝ) × (Fin 3 → ℝ)
abbrev PV := ℝ × HV × JV

/-- the fields that `body` reads, ripple of height r and length l, but for the clock's slope that the ripple brings -/
noncomputable def xi : PV × ℝ → XX := fun ((l, (N, n, h, h', Y, y, P), (a, _, b, bb, s, st, s', u, u', p)), r) =>
  (N + r * a, n, fun i j => h i j + r * l ^ 2 * s i j,
    fun i j => r / 2 * (st i j - ∑ m, l * b m * (h' m i j + r * l * s' m i j) - ∑ m, (h m j + r * l ^ 2 * s m j) * bb i m - ∑ m, (h i m + r * l ^ 2 * s i m) * bb j m),
    fun m i j => h' m i j + r * l * s' m i j, Y + r * l * u, fun i => y i + r * u' i, fun i => P i + r * p i)
lemma xi_cd : ContDiff ℝ ∞ xi := by
  unfold xi
  refine ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ ?_))))))
  · fun_prop
  · fun_prop
  · fun_prop
  · fun_prop
  · fun_prop
  · fun_prop
  · fun_prop
  · fun_prop

/-- the clock's slope times what it meets -/
noncomputable def FF (h : Shape) (s : Fin 3 → Shape) (k : Fin 3) : ℝ := √(Matrix.of h).det * Fl (qi h) (Fin.cons 0 s) k
noncomputable def Phi1 (w : Law) (nu k mu : ℝ) (q : PV × ℝ) : ℝ := body w nu k mu (xi q)
noncomputable def Phi2 : PV × ℝ → ℝ := fun ((l, (_, _, h, h', _, _, _), (_, a', _, _, s, _, s', _, _, _)), ρ) =>
  ∑ k, a' k * FF (fun i j => h i j + ρ * l * s i j) (fun m i j => h' m i j + ρ * s' m i j) k

/-! ### smooth -/
section
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {n : WithTop ℕ∞} {x : E}
lemma cd_mix1 {h : E → Shape} (hh : ∀ i j, ContDiffAt ℝ n (fun z => h z i j) x) (a b : Fin 4) : ContDiffAt ℝ n (fun z => mix 1 0 (h z) a b) x := by
  refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
  · simp only [mix00, PiLp.zero_apply, mul_zero, Finset.sum_const_zero]; exact contDiffAt_const
  · simp only [mix0s, PiLp.zero_apply, mul_zero, Finset.sum_const_zero]; exact contDiffAt_const
  · simp only [mixs0, PiLp.zero_apply, mul_zero, Finset.sum_const_zero]; exact contDiffAt_const
  · exact hh i j
lemma det1 (h : Shape) : (mix 1 0 h).det = -(Matrix.of h).det := by rw [mix_det]; ring
lemma cd_root {h : E → Shape} (hh : ∀ i j, ContDiffAt ℝ n (fun z => h z i j) x) (hd : 0 < (Matrix.of (h x)).det) : ContDiffAt ℝ n (fun z => √(Matrix.of (h z)).det) x := by
  have k := cd_vol (cd_mix1 hh) (by rw [det1]; linarith)
  simp only [mix_vol one_pos, one_mul] at k; exact k
omit [NormedSpace ℝ E] in
lemma det_near {h : E → Shape} (hh : ∀ i j, ContinuousAt (fun z => h z i j) x) (hd : 0 < (Matrix.of (h x)).det) : ∀ᶠ z in 𝓝 x, 0 < (Matrix.of (h z)).det := by
  have c2 : ContinuousAt (fun z => (Matrix.of (h z)).det) x := by
    simp only [Matrix.det_fin_three, Matrix.of_apply]
    have k := hh
    exact ((((((k 0 0).mul (k 1 1)).mul (k 2 2)).sub (((k 0 0).mul (k 1 2)).mul (k 2 1))).sub (((k 0 1).mul (k 1 0)).mul (k 2 2))).add (((k 0 1).mul (k 1 2)).mul (k 2 0))).add (((k 0 2).mul (k 1 0)).mul (k 2 1)) |>.sub (((k 0 2).mul (k 1 1)).mul (k 2 0))
  exact continuousAt_const.eventually_lt c2 hd
lemma cd_qi {h : E → Shape} (hh : ∀ i j, ContDiffAt ℝ n (fun z => h z i j) x) (hd : 0 < (Matrix.of (h x)).det) (i j : Fin 3) : ContDiffAt ℝ n (fun z => qi (h z) i j) x := by
  have k := cd_inv (cd_mix1 hh) (by rw [det1]; linarith : (mix 1 0 (h x)).det ≠ 0) i.succ j.succ
  refine k.congr_of_eventuallyEq ?_
  filter_upwards [det_near (fun i j => (hh i j).continuousAt) hd] with z hz
  rw [mix_inv one_ne_zero 0 (qi_inv hz), inmss]; simp
variable {q A : E → Shape} {s : E → Fin 3 → Shape} (hq : ∀ i j, ContDiffAt ℝ n (fun z => q z i j) x) (hA : ∀ i j, ContDiffAt ℝ n (fun z => A z i j) x) (hs : ∀ m i j, ContDiffAt ℝ n (fun z => s z m i j) x)
include hq
include hA in
lemma cd_up (i j : Fin 3) : ContDiffAt ℝ n (fun z => up (q z) (A z) i j) x := by unfold up; fun_prop
include hs
lemma cd_ga (k i j : Fin 3) : ContDiffAt ℝ n (fun z => ga (q z) (Fin.cons 0 (s z)) k i j) x := by unfold ga; simp only [Fin.cons_succ]; fun_prop
lemma cd_L3 : ContDiffAt ℝ n (fun z => L3 (q z) (Fin.cons 0 (s z))) x := by have := cd_ga hq hs; unfold L3; fun_prop
lemma cd_Fl (k : Fin 3) : ContDiffAt ℝ n (fun z => Fl (q z) (Fin.cons 0 (s z)) k) x := by have := cd_ga hq hs; unfold Fl; fun_prop
end

/-- where the action can be taken to second order -/
structure Good (w : Law) (mu : ℝ) (N : ℝ) (h : Shape) (P : Fin 3 → ℝ) : Prop where
  n0 : 0 < N
  d0 : 0 < (Matrix.of h).det
  p0 : 0 < ∑ i, ∑ j, h i j * P i * P j
  w2 : ContDiffAt ℝ 2 (w.par mu).W √(∑ i, ∑ j, h i j * P i * P j)

lemma body_cd {w : Law} {nu k mu : ℝ} {x : XX} (g : Good w mu x.1 x.2.2.1 x.2.2.2.2.2.2.2) : ContDiffAt ℝ 2 (body w nu k mu) x := by
  have h1 : ∀ i j, ContDiffAt ℝ 2 (fun z : XX => z.2.2.1 i j) x := fun i j => by fun_prop
  have h2 : ∀ i j, ContDiffAt ℝ 2 (fun z : XX => z.2.2.2.1 i j) x := fun i j => by fun_prop
  have h3 : ∀ m i j, ContDiffAt ℝ 2 (fun z : XX => z.2.2.2.2.1 m i j) x := fun m i j => by fun_prop
  have q := cd_qi h1 g.d0
  have r := cd_root h1 g.d0
  have u := cd_up q h2
  have l := cd_L3 q h3
  have f := cd_Fl q h3
  have n : ContDiffAt ℝ 2 (fun z : XX => z.1) x := by fun_prop
  have pp : ContDiffAt ℝ 2 (fun z : XX => ∑ i, ∑ j, z.2.2.1 i j * z.2.2.2.2.2.2.2 i * z.2.2.2.2.2.2.2 j) x := by fun_prop
  have W : ContDiffAt ℝ 2 (fun z : XX => (w.par mu).W √(∑ i, ∑ j, z.2.2.1 i j * z.2.2.2.2.2.2.2 i * z.2.2.2.2.2.2.2 j)) x := ContDiffAt.comp x (g := (w.par mu).W) g.w2 (pp.sqrt g.p0.ne')
  have rn := r.div n g.n0.ne'
  have a1 : ContDiffAt ℝ 2 (fun z : XX => ∑ i, ∑ j, up (qi z.2.2.1) z.2.2.2.1 i j * up (qi z.2.2.1) z.2.2.2.1 j i - (1 + w.lam) * (∑ i, up (qi z.2.2.1) z.2.2.2.1 i i) ^ 2) x := by fun_prop
  have a2 : ContDiffAt ℝ 2 (fun z : XX => z.1 * L3 (qi z.2.2.1) (Fin.cons 0 z.2.2.2.2.1) - ∑ i, z.2.1 i * Fl (qi z.2.2.1) (Fin.cons 0 z.2.2.2.2.1) i) x := by fun_prop
  have a3 : ContDiffAt ℝ 2 (fun z : XX => ∑ i, z.2.2.2.2.2.2.2 i * z.2.2.2.2.2.2.1 i) x := by fun_prop
  have a4 : ContDiffAt ℝ 2 (fun z : XX => z.2.2.2.2.2.1) x := by fun_prop
  exact ((((rn.mul a1).add (r.mul a2)).sub (contDiffAt_const.mul (n.mul r))).div_const _).add (r.mul (((a3.sub (n.mul W)).add (a4.mul contDiffAt_const)).add contDiffAt_const))

/-- the fields at rest alone -/
lemma xi_zero (l : ℝ) (N : ℝ) (n : Fin 3 → ℝ) (h : Shape) (h' : Fin 3 → Shape) (Y : ℝ) (y P : Fin 3 → ℝ) (J : JV) : xi ((l, (N, n, h, h', Y, y, P), J), 0) = (N, n, h, 0, h', Y, y, P) := by
  obtain ⟨a, a', b, bb, s, st, s', u, u', p⟩ := J
  simp [xi]; rfl

lemma Phi1_cd {w : Law} {nu k mu l : ℝ} {H : HV} (g : Good w mu H.1 H.2.2.1 H.2.2.2.2.2.2) (J : JV) : ContDiffAt ℝ 2 (Phi1 w nu k mu) ((l, H, J), 0) := by
  obtain ⟨N, n, h, h', Y, y, P⟩ := H
  refine ContDiffAt.comp _ (g := body w nu k mu) ?_ (xi_cd.of_le (by simp)).contDiffAt
  rw [xi_zero]; exact body_cd g
lemma Phi2_cd {l : ℝ} {H : HV} (hd : 0 < (Matrix.of H.2.2.1).det) (J : JV) : ContDiffAt ℝ 2 Phi2 ((l, H, J), 0) := by
  obtain ⟨N, n, h, h', Y, y, P⟩ := H
  have h1 : ∀ i j, ContDiffAt ℝ 2 (fun z : PV × ℝ => z.1.2.1.2.2.1 i j + z.2 * z.1.1 * z.1.2.2.2.2.2.2.1 i j) ((l, (N, n, h, h', Y, y, P), J), 0) := fun i j => by fun_prop
  have h3 : ∀ m i j, ContDiffAt ℝ 2 (fun z : PV × ℝ => z.1.2.1.2.2.2.1 m i j + z.2 * z.1.2.2.2.2.2.2.2.2.1 m i j) ((l, (N, n, h, h', Y, y, P), J), 0) := fun m i j => by fun_prop
  have hd' : 0 < (Matrix.of fun i j => h i j + (0 : ℝ) * l * J.2.2.2.2.1 i j).det := by simpa using hd
  have q := cd_qi h1 hd'
  have r := cd_root h1 hd'
  have f := cd_Fl q h3
  have a : ∀ k, ContDiffAt ℝ 2 (fun z : PV × ℝ => z.1.2.2.2.1 k) ((l, (N, n, h, h', Y, y, P), J), 0) := fun k => by fun_prop
  exact ContDiffAt.sum fun k _ => (a k).mul (r.mul (f k))

/-! ### the first order is linear in the ripple -/
noncomputable def eta (l : ℝ) : HV → JV → XX := fun (_, _, h, h', _, _, _) (a, _, b, bb, s, st, s', u, u', p) =>
  (a, 0, fun i j => l ^ 2 * s i j, fun i j => 1 / 2 * (st i j - ∑ m, l * b m * h' m i j - ∑ m, h m j * bb i m - ∑ m, h i m * bb j m), fun m i j => l * s' m i j, l * u, u', p)
lemma xi_d (l : ℝ) (H : HV) (J : JV) : HasDerivAt (fun r => xi ((l, H, J), r)) (eta l H J) 0 := by
  obtain ⟨N, n, h, h', Y, y, P⟩ := H
  obtain ⟨a, a', b, bb, s, st, s', u, u', p⟩ := J
  have i : HasDerivAt (fun r : ℝ => r) 1 0 := hasDerivAt_id 0
  have lin1 : ∀ x y : ℝ, HasDerivAt (fun r : ℝ => x + r * y) y 0 := fun x y => by simpa using (i.mul_const y).const_add x
  unfold xi eta
  refine HasDerivAt.prodMk (lin1 _ _) (HasDerivAt.prodMk (hasDerivAt_const _ _) (HasDerivAt.prodMk ?_ (HasDerivAt.prodMk ?_ (HasDerivAt.prodMk ?_ (HasDerivAt.prodMk ?_ (HasDerivAt.prodMk ?_ ?_))))))
  · refine hasDerivAt_pi.2 fun i => hasDerivAt_pi.2 fun j => ?_
    simp only [mul_assoc]; exact lin1 _ _
  · refine hasDerivAt_pi.2 fun i' => hasDerivAt_pi.2 fun j => ?_
    have c : DifferentiableAt ℝ (fun r : ℝ => st i' j - ∑ m, l * b m * (h' m i' j + r * l * s' m i' j) - ∑ m, (h m j + r * l ^ 2 * s m j) * bb i' m - ∑ m, (h i' m + r * l ^ 2 * s i' m) * bb j m) 0 := by fun_prop
    exact ((i.div_const 2).mul c.hasDerivAt).congr_deriv (by simp)
  · refine hasDerivAt_pi.2 fun m => hasDerivAt_pi.2 fun i => hasDerivAt_pi.2 fun j => ?_
    simp only [mul_assoc]; exact lin1 _ _
  · simp only [mul_assoc]; exact lin1 _ _
  · exact hasDerivAt_pi.2 fun i => lin1 _ _
  · exact hasDerivAt_pi.2 fun i => lin1 _ _
lemma eta_sub (l : ℝ) (H : HV) (J J' : JV) : eta l H (J' - J) = eta l H J' - eta l H J := by
  obtain ⟨N, n, h, h', Y, y, P⟩ := H
  obtain ⟨a, a', b, bb, s, st, s', u, u', p⟩ := J
  obtain ⟨a1, a1', b1, bb1, s1, st1, s1', u1, u1', p1⟩ := J'
  simp only [eta, Prod.mk_sub_mk, Pi.sub_apply, Prod.mk.injEq, Fin.sum_univ_three, sub_zero, true_and]
  refine ⟨?_, ?_, ?_, ?_⟩
  · funext i j; simp only [Pi.sub_apply]; ring
  · funext i j; simp only [Pi.sub_apply]; ring
  · funext m i j; simp only [Pi.sub_apply]; ring
  · exact ⟨by ring, trivial⟩
lemma lin_eta {w : Law} {nu k mu l : ℝ} {H : HV} (g : Good w mu H.1 H.2.2.1 H.2.2.2.2.2.2) (J : JV) : lin (Phi1 w nu k mu) (l, H, J) = fderiv ℝ (body w nu k mu) (xi ((l, H, 0), 0)) (eta l H J) := by
  have e : xi ((l, H, 0), 0) = xi ((l, H, J), 0) := by obtain ⟨N, n, h, h', Y, y, P⟩ := H; rw [xi_zero, xi_zero]
  have b : DifferentiableAt ℝ (body w nu k mu) (xi ((l, H, J), 0)) := by
    obtain ⟨N, n, h, h', Y, y, P⟩ := H; rw [xi_zero]; exact (body_cd g).differentiableAt (by simp)
  rw [e]
  exact (b.hasFDerivAt.comp_hasDerivAt (0 : ℝ) (xi_d l H J)).deriv
lemma lin1_sub {w : Law} {nu k mu l : ℝ} {H : HV} (g : Good w mu H.1 H.2.2.1 H.2.2.2.2.2.2) (J J' : JV) :
    lin (Phi1 w nu k mu) (l, H, J' - J) = lin (Phi1 w nu k mu) (l, H, J') - lin (Phi1 w nu k mu) (l, H, J) := by
  rw [lin_eta g, lin_eta g, lin_eta g, eta_sub, map_sub]
lemma Phi2_sub (l : ℝ) (H : HV) (J J' : JV) : Phi2 ((l, H, J' - J), 0) = Phi2 ((l, H, J'), 0) - Phi2 ((l, H, J), 0) := by
  obtain ⟨N, n, h, h', Y, y, P⟩ := H
  obtain ⟨a, a', b, bb, s, st, s', u, u', p⟩ := J
  obtain ⟨a1, a1', b1, bb1, s1, st1, s1', u1, u1', p1⟩ := J'
  simp only [Phi2, Prod.mk_sub_mk, Pi.sub_apply, zero_mul, add_zero, Fin.sum_univ_three]; ring
end LCC10
