import LCC10_S3
/-! S7: fields at rest that the action allows are there. Flat slices, an even flux along the third axis, a clock N = cosh(κ x3), kappa^2 = 8 pi G P s, and Lam = - 8 pi G W(P). -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine)

/-! ### first order on flat slices -/
/-- the leading order of what is known to second order -/
lemma lead {f g : ℝ → ℝ} {a t : ℝ} (hg : ContinuousAt g 0) (e : ∀ r, f r = a + r * t + r ^ 2 * g r) : HasDerivAt f t 0 := by
  have h : HasDerivAt (fun r => r ^ 2 * g r) 0 0 := by
    rw [hasDerivAt_iff_tendsto_slope_zero]
    have k : Tendsto (fun r : ℝ => r * g r) (𝓝[≠] 0) (𝓝 0) := by
      have := (continuousAt_id.mul hg).tendsto; simp only [id, Pi.mul_apply, zero_mul] at this; exact this.mono_left nhdsWithin_le_nhds
    refine k.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    have : (r : ℝ) ≠ 0 := hr
    simp; field_simp
  have := (((hasDerivAt_id (0 : ℝ)).mul_const t).const_add a).add h
  rw [show f = (fun r => a + id r * t) + fun r => r ^ 2 * g r from funext fun r => by simp [e r]]
  exact this.congr_deriv (by ring)

section flat
variable {w : Law} {mu : ℝ} {N : ℝ} {n P y : Fin 3 → ℝ} {Y a : ℝ} {a' v : Fin 3 → ℝ} {bb s st : Shape} {s' : Fin 3 → Shape} {u : ℝ} {u' p : Fin 3 → ℝ}

lemma flat_cd (s : Shape) : (∀ i j, ContinuousAt (fun r : ℝ => qi (fun i j => id3 i j + r * 1 ^ 2 * s i j) i j) 0) ∧ HasDerivAt (fun r : ℝ => √(Matrix.of fun i j => id3 i j + r * 1 ^ 2 * s i j).det) ((∑ i, s i i) / 2) 0 := by
  have hh : ∀ i j, ContDiffAt ℝ 1 (fun r : ℝ => id3 i j + r * 1 ^ 2 * s i j) 0 := fun i j => by fun_prop
  have z : (fun i j => id3 i j + (0 : ℝ) * 1 ^ 2 * s i j) = id3 := by funext i j; ring
  have d : (Matrix.of fun i j => id3 i j + (0 : ℝ) * 1 ^ 2 * s i j).det = 1 := by rw [z, id3_det]
  refine ⟨fun i j => (cd_qi (h := fun r : ℝ => fun i j => id3 i j + r * 1 ^ 2 * s i j) hh (by rw [d]; exact one_pos) i j).continuousAt, ?_⟩
  have k : HasDerivAt (fun r : ℝ => (Matrix.of fun i j => id3 i j + r * 1 ^ 2 * s i j).det) (∑ i, s i i) 0 := by
    refine lead (a := 1) (g := fun r => s 0 0 * s 1 1 + s 0 0 * s 2 2 + s 1 1 * s 2 2 - s 0 1 * s 1 0 - s 0 2 * s 2 0 - s 1 2 * s 2 1 + r * (s 0 0 * s 1 1 * s 2 2 - s 0 0 * s 1 2 * s 2 1 - s 0 1 * s 1 0 * s 2 2 + s 0 1 * s 1 2 * s 2 0 + s 0 2 * s 1 0 * s 2 1 - s 0 2 * s 1 1 * s 2 0)) (by fun_prop) fun r => ?_
    simp [Matrix.det_fin_three, id3, Fin.sum_univ_three]; ring
  exact (k.sqrt (by rw [d]; exact one_ne_zero)).congr_deriv (by rw [d]; simp)

lemma Fl_r (q : Shape) (s : Fin 3 → Shape) (r : ℝ) (k : Fin 3) : Fl q (Fin.cons 0 fun m i j => r * s m i j) k = r * Fl q (Fin.cons 0 s) k := by
  simp only [Fl, ga, Fin.cons_succ, Fin.sum_univ_three]; ring
lemma ga_r (q : Shape) (s : Fin 3 → Shape) (r : ℝ) (k i j : Fin 3) : ga q (Fin.cons 0 fun m i j => r * s m i j) k i j = r * ga q (Fin.cons 0 s) k i j := by
  simp only [ga, Fin.cons_succ, Fin.sum_univ_three]; ring
lemma L3_r (q : Shape) (s : Fin 3 → Shape) (r : ℝ) : L3 q (Fin.cons 0 fun m i j => r * s m i j) = r ^ 2 * L3 q (Fin.cons 0 s) := by
  unfold L3; simp only [ga_r, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => by ring
lemma up_r (q E : Shape) (r : ℝ) (i j : Fin 3) : up q (fun i j => r * E i j) i j = r * up q E i j := by
  simp only [up, Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by ring

/-- THE FIRST ORDER on flat slices that do not bend -/
lemma flat_first (hN : 0 < N) (hP : 0 < ∑ i, P i ^ 2) {T W0 W1 : ℝ} (hT : T = ∑ i, s i i) (h0 : (w.par mu).W √(∑ i, P i ^ 2) = W0) (h1 : (w.par mu).slope √(∑ i, P i ^ 2) = W1) :
    lin (Phi1 w 0 0 mu) (1, (N, n, id3, fun _ _ _ => 0, Y, y, P), (a, a', v, bb, s, st, s', u, u', p))
      = (-(∑ i, n i * Fl id3 (Fin.cons 0 s') i) - 2 * w.Lam * (a + N * (T / 2))) / (16 * Real.pi * w.c.G)
        + T / 2 * (∑ i, P i * y i - N * W0) + (∑ i, (P i * u' i + p i * y i) - a * W0 - N * (W1 * ((∑ i, ∑ j, s i j * P i * P j + 2 * ∑ i, P i * p i) / (2 * √(∑ i, P i ^ 2))))) := by
  obtain ⟨qc, dd⟩ := flat_cd s
  rw [← hT] at dd
  set q : ℝ → Shape := fun r => qi (fun i j => id3 i j + r * 1 ^ 2 * s i j) with hq
  set d : ℝ → ℝ := fun r => √(Matrix.of fun i j => id3 i j + r * 1 ^ 2 * s i j).det with hd
  have z0 : (fun i j => id3 i j + (0 : ℝ) * 1 ^ 2 * s i j) = id3 := by funext i j; ring
  have q0 : q 0 = id3 := by simp only [hq, z0, id3_qi]
  have d0 : d 0 = 1 := by simp only [hd, z0, id3_det, Real.sqrt_one]
  -- the bending rate over r
  let E : ℝ → Shape := fun r i j => 1 / 2 * (st i j - ∑ m, 1 * v m * (0 + r * 1 * s' m i j) - ∑ m, (id3 m j + r * 1 ^ 2 * s m j) * bb i m - ∑ m, (id3 i m + r * 1 ^ 2 * s i m) * bb j m)
  have Ec : ∀ i j, ContinuousAt (fun r => E r i j) 0 := fun i j => by simp only [E]; fun_prop
  let g1 : ℝ → ℝ := fun r => ∑ i, ∑ j, up (q r) (E r) i j * up (q r) (E r) j i - (1 + w.lam) * (∑ i, up (q r) (E r) i i) ^ 2
  have uc : ∀ i j, ContinuousAt (fun r => up (q r) (E r) i j) 0 := fun i j => by
    unfold up; exact tendsto_finsetSum _ fun l _ => (qc i l).mul (Ec l j)
  have g1c : ContinuousAt g1 0 := (tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (uc i j).mul (uc j i)).sub (tendsto_const_nhds.mul ((tendsto_finsetSum _ fun i _ => uc i i).pow 2))
  have gac : ∀ k i j, ContinuousAt (fun r => ga (q r) (Fin.cons 0 s') k i j) 0 := fun k i j => by
    unfold ga; exact tendsto_const_nhds.mul (tendsto_finsetSum _ fun l _ => (qc k l).mul tendsto_const_nhds)
  have L3c : ContinuousAt (fun r => L3 (q r) (Fin.cons 0 s')) 0 := by
    unfold L3; exact tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => tendsto_finsetSum _ fun k _ => tendsto_finsetSum _ fun l _ => (qc i j).mul (((gac k i l).mul (gac l j k)).sub ((gac k i j).mul (gac l k l)))
  have Flc : ∀ k, ContinuousAt (fun r => Fl (q r) (Fin.cons 0 s') k) 0 := fun k => by
    unfold Fl; exact (tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (qc i j).mul (gac k i j)).sub (tendsto_finsetSum _ fun j _ => (qc k j).mul (tendsto_finsetSum _ fun l _ => gac l j l))
  have nd : HasDerivAt (fun r : ℝ => N + r * a) a 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const a).const_add N
  have n0 : N + 0 * a ≠ 0 := by simpa using hN.ne'
  have nc : ContinuousAt (fun r : ℝ => N + r * a) 0 := nd.continuousAt
  -- first the bending
  have t1 : HasDerivAt (fun r => d r / (N + r * a) * (r ^ 2 * g1 r) + d r * ((N + r * a) * (r ^ 2 * L3 (q r) (Fin.cons 0 s')))) 0 0 :=
    lead (a := 0) (g := fun r => d r / (N + r * a) * g1 r + d r * ((N + r * a) * L3 (q r) (Fin.cons 0 s'))) (((dd.continuousAt.div nc n0).mul g1c).add (dd.continuousAt.mul (nc.mul L3c))) fun r => by ring
  have t2 : HasDerivAt (fun r => r * (d r * ∑ i, n i * Fl (q r) (Fin.cons 0 s') i)) (∑ i, n i * Fl id3 (Fin.cons 0 s') i) 0 := by
    have c : ContinuousAt (fun r => d r * ∑ i, n i * Fl (q r) (Fin.cons 0 s') i) 0 := dd.continuousAt.mul (tendsto_finsetSum _ fun i _ => tendsto_const_nhds.mul (Flc i))
    rw [hasDerivAt_iff_tendsto_slope_zero]
    have k := c.tendsto; simp only [d0, q0, one_mul] at k
    refine (k.mono_left nhdsWithin_le_nhds).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    have : (r : ℝ) ≠ 0 := hr
    simp; field_simp
  have t3 : HasDerivAt (fun r => (N + r * a) * d r) (a + N * (T / 2)) 0 := (nd.fun_mul dd).congr_deriv (by rw [d0]; ring)
  -- the push
  let U : ℝ → ℝ := fun r => ∑ i, ∑ j, (id3 i j + r * 1 ^ 2 * s i j) * (P i + r * p i) * (P j + r * p j)
  have U0 : U 0 = ∑ i, P i ^ 2 := by simp [U, id3, Fin.sum_univ_three]; ring
  have Ud : HasDerivAt U (∑ i, ∑ j, s i j * P i * P j + 2 * ∑ i, P i * p i) 0 :=
    lead (a := ∑ i, P i ^ 2) (g := fun r => ∑ i, p i ^ 2 + ∑ i, ∑ j, (s i j * (P i * p j + p i * P j) + r * (s i j * p i * p j))) (by fun_prop) fun r => by simp [U, id3, Fin.sum_univ_three]; ring
  have Wd : HasDerivAt (fun r => (w.par mu).W √(U r)) (W1 * ((∑ i, ∑ j, s i j * P i * P j + 2 * ∑ i, P i * p i) / (2 * √(∑ i, P i ^ 2)))) 0 := by
    have k := Ud.sqrt (by rw [U0]; exact hP.ne')
    have := HasDerivAt.comp (h₂ := (w.par mu).W) (0 : ℝ) ((w.par mu).W_deriv √(U 0)) k
    rw [U0, h1] at this; exact this
  have pd : HasDerivAt (fun r => ∑ i, (P i + r * p i) * (y i + r * u' i)) (∑ i, (P i * u' i + p i * y i)) 0 :=
    lead (a := ∑ i, P i * y i) (g := fun _ => ∑ i, p i * u' i) continuousAt_const fun r => by simp only [Fin.sum_univ_three]; ring
  have F := (((t1.fun_sub t2).fun_sub (t3.const_mul (2 * w.Lam))).div_const (16 * Real.pi * w.c.G)).fun_add (dd.fun_mul (pd.fun_sub (nd.fun_mul Wd)))
  have e : (fun r => Phi1 w 0 0 mu ((1, (N, n, id3, fun _ _ _ => 0, Y, y, P), (a, a', v, bb, s, st, s', u, u', p)), r)) = fun r =>
      (d r / (N + r * a) * (r ^ 2 * g1 r) + d r * ((N + r * a) * (r ^ 2 * L3 (q r) (Fin.cons 0 s'))) - r * (d r * ∑ i, n i * Fl (q r) (Fin.cons 0 s') i) - 2 * w.Lam * ((N + r * a) * d r)) / (16 * Real.pi * w.c.G)
      + d r * (∑ i, (P i + r * p i) * (y i + r * u' i) - (N + r * a) * (w.par mu).W √(U r)) := by
    funext r
    have E1 : (fun i j : Fin 3 => r / 2 * (st i j - ∑ m, 1 * v m * (0 + r * 1 * s' m i j) - ∑ m, (id3 m j + r * 1 ^ 2 * s m j) * bb i m - ∑ m, (id3 i m + r * 1 ^ 2 * s i m) * bb j m)) = fun i j => r * E r i j := by
      funext i j; simp only [E]; ring
    have S1 : (fun m i j => 0 + r * 1 * s' m i j) = fun m i j => r * s' m i j := by funext m i j; ring
    have g1r : ∑ i, ∑ j, r * up (q r) (E r) i j * (r * up (q r) (E r) j i) - (1 + w.lam) * (∑ i, r * up (q r) (E r) i i) ^ 2 = r ^ 2 * g1 r := by simp only [g1, Fin.sum_univ_three]; ring
    simp only [Phi1, xi, body, E1, S1, up_r, Fl_r, L3_r]
    simp only [hq] at g1r; rw [g1r]
    simp only [hq, hd, U]
    have fl : ∀ A : Shape, ∑ i, n i * (r * Fl A (Fin.cons 0 s') i) = r * ∑ i, n i * Fl A (Fin.cons 0 s') i := fun A => by simp only [Fin.sum_univ_three]; ring
    rw [fl]; ring
  show deriv (fun r => Phi1 w 0 0 mu ((1, (N, n, id3, fun _ _ _ => 0, Y, y, P), (a, a', v, bb, s, st, s', u, u', p)), r)) 0 = _
  rw [e, F.deriv]
  simp only [d0, zero_mul, add_zero, U0, h0]; ring
end flat

/-! ### the fields -/
section world
variable (w : Law) (mu s : ℝ)
/-- the flux whose slope is s -/
noncomputable def fx : ℝ := carry (w.par mu) s
noncomputable def kx : ℝ := √(8 * Real.pi * w.c.G * fx w mu s * s)
noncomputable def ax : Space := EuclideanSpace.single 2 1
noncomputable def HH : Home where
  N x := Real.cosh (kx w mu s * x 2)
  h _ := id3
  Y x := s * Real.sinh (kx w mu s * x 2) / kx w mu s
  P _ := fx w mu s • ax
  nu := 0
  kap := 0
  mu := mu
  Q _ := 0
  Z _ := 0
  Xi _ := 0
/-- no matter -/
def noth (k : ℕ) : Fin k → Kind := fun _ => ⟨fun _ => 0, fun _ => 0, 0⟩

variable {w mu s} (hs : 0 < s)
include hs
lemma fx_pos : 0 < fx w mu s := LCC9.carry_pos _ hs
lemma kx_sq : kx w mu s ^ 2 = 8 * Real.pi * w.c.G * fx w mu s * s := by
  have := fx_pos (w := w) (mu := mu) hs; have := w.c.hG; have := Real.pi_pos; exact Real.sq_sqrt (by positivity)
lemma kx_pos : 0 < kx w mu s := by
  have := fx_pos (w := w) (mu := mu) hs; have := w.c.hG; have := Real.pi_pos; exact Real.sqrt_pos.2 (by positivity)
omit hs in
lemma ax_norm : ‖ax‖ = 1 := by simp [ax]
lemma b_norm : ‖s • ax‖ = s := by rw [norm_smul, ax_norm, mul_one, Real.norm_of_nonneg hs.le]
lemma b_calm : calm (w.par mu) (s • ax) = fx w mu s • ax := by unfold LCC9.calm; rw [b_norm hs, smul_smul, div_mul_cancel₀ _ hs.ne']; rfl

omit hs in
lemma c2 : ContDiff ℝ ∞ fun x : Space => kx w mu s * x 2 := contDiff_const.mul (EuclideanSpace.proj (2 : Fin 3) : Space →L[ℝ] ℝ).contDiff
lemma world_pre (k : ℕ) (hD : (w.par mu).D0 < 1) (hne : s ≠ (w.par mu).edge) {R : ℝ} (hR : 0 < R) : Pre w (noth k) (HH w mu s) 0 R (s • ax) where
  R0 := hR
  N x _ := ⟨(Real.contDiff_cosh.comp (c2 (w := w) (mu := mu) (s := s))).contDiffAt, Real.cosh_pos _⟩
  h x _ := ⟨contDiffAt_const, by show (Matrix.of id3).PosDef; rw [id3_of]; exact Matrix.PosDef.one⟩
  Y x _ := ((contDiff_const.mul (Real.contDiff_sinh.comp (c2 (w := w) (mu := mu) (s := s)))).div_const _).contDiffAt
  P x _ := contDiffAt_const
  M j := ⟨continuousOn_const, continuousOn_const⟩
  here := ⟨by simp [HH], rfl⟩
  low := hD
  push := ⟨smul_ne_zero hs.ne' (norm_pos_iff.1 (by rw [ax_norm]; exact one_pos)), by rw [b_norm hs]; exact hne, (b_calm hs).symm⟩

lemma world_good (hD : (w.par mu).D0 < 1) (hne : s ≠ (w.par mu).edge) (x : Space) : Gd w (HH w mu s) x := by
  have k := nice (w := w) (mu := mu) (b := s • ax) hD (smul_ne_zero hs.ne' (norm_pos_iff.1 (by rw [ax_norm]; exact one_pos))) (by rw [b_norm hs]; exact hne)
  rw [b_calm hs] at k
  exact ⟨Real.cosh_pos _, k.d0, k.p0, k.w2⟩

omit hs in
lemma lin2 (x : Space) (i : Fin 3) {f : ℝ → ℝ} {f' : ℝ} (h : HasDerivAt f f' (kx w mu s * x 2)) : ds i (fun x : Space => f (kx w mu s * x 2)) x = if i = 2 then kx w mu s * f' else 0 := by
  have l : HasFDerivAt (fun x : Space => kx w mu s * x 2) (kx w mu s • (EuclideanSpace.proj (2 : Fin 3) : Space →L[ℝ] ℝ)) x := (EuclideanSpace.proj (2 : Fin 3) : Space →L[ℝ] ℝ).hasFDerivAt.const_mul _
  have := h.comp_hasFDerivAt x l
  unfold ds; rw [show (fun x : Space => f (kx w mu s * x 2)) = f ∘ fun x : Space => kx w mu s * x 2 from rfl, this.fderiv]
  show f' * (kx w mu s * (EuclideanSpace.single i (1 : ℝ) : Space) 2) = _
  rw [PiLp.single_apply]; simp only [eq_comm (a := (2 : Fin 3))]
  split_ifs <;> ring

lemma world_hv (x : Space) : hv (HH w mu s) x = (Real.cosh (kx w mu s * x 2), fun i => if i = 2 then kx w mu s * Real.sinh (kx w mu s * x 2) else 0, id3, fun _ _ _ => 0, (HH w mu s).Y x,
    fun i => if i = 2 then s * Real.cosh (kx w mu s * x 2) else 0, fun i => if i = 2 then fx w mu s else 0) := by
  have k0 := (kx_pos (w := w) (mu := mu) hs).ne'
  have a1 : ∀ i, ds i (HH w mu s).N x = if i = 2 then kx w mu s * Real.sinh (kx w mu s * x 2) else 0 := fun i => lin2 x i (Real.hasDerivAt_cosh _)
  have a2 : ∀ i, ds i (HH w mu s).Y x = if i = 2 then s * Real.cosh (kx w mu s * x 2) else 0 := fun i => by
    have := lin2 (w := w) (mu := mu) (s := s) x i (f := fun t => s * Real.sinh t / kx w mu s) (((Real.hasDerivAt_sinh _).const_mul s).div_const _)
    refine this.trans ?_; split_ifs
    · field_simp
    · rfl
  have a3 : ∀ m i j, ds m (fun z => (HH w mu s).h z i j) x = 0 := fun m i j => by show fderiv ℝ (fun _ : Space => id3 i j) x _ = 0; simp
  have a4 : ∀ i, (HH w mu s).P x i = if i = 2 then fx w mu s else 0 := fun i => by simp [HH, ax, PiLp.single_apply]
  unfold hv; simp only [a1, a2, a3, a4]; rfl

/-! ### the first order is a sum of slopes -/
variable {k : ℕ} {X : Rip k}
/-- 1 along the axis -/
def on2 (m : Fin 3) (v : ℝ) : ℝ := if m = 2 then v else 0
noncomputable def tr (X : Rip k) (e : Event) : ℝ := ∑ i, X.s e i i
omit hs in
variable (w mu s) in
noncomputable def Fx (X : Rip k) : Fin 4 → Event → ℝ := Fin.cons (fun _ => 0) fun m e =>
  -(16 * Real.pi * w.c.G)⁻¹ * (kx w mu s * (Real.sinh (kx w mu s * e 3) * (X.s e m 2 - on2 m (tr X e)))) + on2 m (fx w mu s * X.u e)

omit hs in
lemma sinh_D (e : Event) (m : Fin 3) : HasD m.succ (fun e : Event => Real.sinh (kx w mu s * e 3)) (on2 m (kx w mu s * Real.cosh (kx w mu s * e 3))) e := by
  have l : HasFDerivAt (fun e : Event => kx w mu s * e 3) (kx w mu s • (ContinuousLinearMap.proj (3 : Fin 4) : Event →L[ℝ] ℝ)) e := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) (3 : Fin 4)).hasFDerivAt.const_mul _
  have k := (Real.hasDerivAt_sinh (kx w mu s * e 3)).comp_hasFDerivAt e l
  refine ⟨k.differentiableAt, ?_⟩
  unfold D; rw [show (fun e : Event => Real.sinh (kx w mu s * e 3)) = Real.sinh ∘ fun e : Event => kx w mu s * e 3 from rfl, k.fderiv]
  fin_cases m <;> simp [on2, Pi.single_apply]
  · ring
omit hs in
lemma on2_D {m l : Fin 3} {f : Event → ℝ} {f' : ℝ} {e : Event} (h : HasD l.succ f f' e) : HasD l.succ (fun e => on2 m (f e)) (on2 m f') e := by unfold on2; split_ifs; exacts [h, HasD.const 0]

lemma first_is_net (hW : w.Lam = -(8 * Real.pi * w.c.G * (w.par mu).W (fx w mu s))) (S : Smooth univ X) (e : Event) : lnr w (noth k) (HH w mu s) 0 X 1 e = ∑ c, D c (Fx w mu s X c) e := by
  have p0 := fx_pos (w := w) (mu := mu) hs
  have hG := w.c.hG; have hpi := Real.pi_pos
  have K2 := kx_sq (w := w) (mu := mu) hs
  set κ := kx w mu s with hκ
  set p := fx w mu s with hp
  have x3 : ((0 : Space) + (1 : ℝ) • place e) 2 = e 3 := by simp [place]
  have ss := fun i j => cS S (e := e) trivial i j
  have sy : ∀ i j, X.s e i j = X.s e j i := S.sym e
  have ds' : ∀ m i j : Fin 3, D m.succ (fun z => X.s z i j) e = D m.succ (fun z => X.s z j i) e := fun m i j => by rw [show (fun z => X.s z i j) = fun z => X.s z j i from funext fun z => S.sym z i j]
  have PP : ∑ i : Fin 3, (if i = 2 then p else 0) ^ 2 = p ^ 2 := by simp [Fin.sum_univ_three]
  have sq : √(∑ i : Fin 3, (if i = 2 then p else 0) ^ 2) = p := by rw [PP, Real.sqrt_sq p0.le]
  have W1 : (w.par mu).slope √(∑ i : Fin 3, (if i = 2 then p else 0) ^ 2) = s := by rw [sq]; exact LCC9.slope_carry _ hs
  -- no matter, and nothing from the clock's own slope
  have f2 : Phi2 (pv (HH w mu s) 0 X (1, e), 0) = 0 := by
    unfold pv jv; rw [world_hv hs]
    simp only [Phi2, FF, Fl, ga, Fin.cons_succ, zero_mul, add_zero, mul_zero, Finset.sum_const_zero, sub_zero]
  have L : lnr w (noth k) (HH w mu s) 0 X 1 e = lin (Phi1 w 0 0 mu) (pv (HH w mu s) 0 X (1, e)) := by
    unfold lnr; rw [f2]; simp [noth]; rfl
  rw [L]; unfold pv jv; rw [world_hv hs]
  rw [flat_first (Real.cosh_pos _) (by rw [PP]; positivity) (T := tr X e) rfl rfl W1, sq, x3]
  dsimp only
  simp only [id3_Fl (s := fun m i j => D m.succ (fun z => X.s z i j) e) (fun m i j => ds' m i j)]
  -- the slopes of the sum
  have trd : ∀ m : Fin 3, HasD m.succ (tr X) (∑ i, D m.succ (fun z => X.s z i i) e) e := fun m => HasD.sum Finset.univ fun i => HasD.of (ss i i)
  have q : ∀ m : Fin 3, D m.succ (Fx w mu s X m.succ) e = -(16 * Real.pi * w.c.G)⁻¹ * (κ * (Real.sinh (κ * e 3) * (D m.succ (fun z => X.s z m 2) e - on2 m (∑ i, D m.succ (fun z => X.s z i i) e)) + on2 m (κ * Real.cosh (κ * e 3)) * (X.s e m 2 - on2 m (tr X e)))) + on2 m (p * D m.succ X.u e) := fun m =>
    ((((hmul (sinh_D (w := w) (mu := mu) (s := s) e m) ((HasD.of (ss m 2)).sub (on2_D (trd m)))).cmul κ).cmul (-(16 * Real.pi * w.c.G)⁻¹)).add (on2_D ((HasD.of (S.u e trivial)).cmul p))).v
  have q0 : D 0 (Fx w mu s X 0) e = 0 := (HasD.const 0).v
  have rs : ∑ c, D c (Fx w mu s X c) e = D 0 (Fx w mu s X 0) e + ∑ m : Fin 3, D m.succ (Fx w mu s X m.succ) e := Fin.sum_univ_succ _
  rw [rs, q0]; simp only [q]
  have hg : (16 * Real.pi * w.c.G)⁻¹ * (16 * Real.pi * w.c.G) = 1 := inv_mul_cancel₀ (by positivity)
  have dv : ∀ A B : ℝ, (A * p * p + 2 * (p * B)) / (2 * p) = A * p / 2 + B := fun A B => by field_simp
  have s1 : ∑ i : Fin 3, ∑ j : Fin 3, X.s e i j * (if i = 2 then p else 0) * (if j = 2 then p else 0) = X.s e 2 2 * p * p := by simp [Fin.sum_univ_three]
  have s2 : ∑ i : Fin 3, (if i = 2 then p else 0) * X.p e i = p * X.p e 2 := by simp [Fin.sum_univ_three]
  rw [s1, s2, dv, hW, div_eq_mul_inv]
  have y1 := ds' 0 0 2; have y2 := ds' 1 1 2
  generalize (16 * Real.pi * w.c.G)⁻¹ = g at *
  generalize (w.par mu).W p = W0 at *
  simp [Fin.sum_univ_three, on2] at y1 y2 ⊢
  rw [y1, y2]
  linear_combination (exp := 1) (W0 * (X.a e + Real.cosh (κ * e 3) * (tr X e / 2)) + Real.cosh (κ * e 3) * (X.s e 2 2 - tr X e) * p * s / 2) * hg + g * Real.cosh (κ * e 3) * (X.s e 2 2 - tr X e) * K2

/-! ### the whole action does not change to first order -/
omit hs in
lemma short_one (X : Rip k) : short 0 1 X = X := by
  have g : ∀ e, glass 0 1 e = e := fun e => by funext c; refine Fin.cases ?_ (fun i => ?_) c <;> simp [glass]
  simp only [short, g, one_smul, one_pow, one_mul]

lemma world_rests (hD : (w.par mu).D0 < 1) (hne : s ≠ (w.par mu).edge) (hW : w.Lam = -(8 * Real.pi * w.c.G * (w.par mu).W (fx w mu s))) {A : Set Event} (B : Bump A X) : HasDerivAt (fun r => shift w (noth k) (HH w mu s) still X r) 0 0 := by
  have SX : Smooth univ X := B.smooth
  have S0 : Smooth univ (still : Rip k) := still_smooth
  obtain ⟨C, hC, _, h0⟩ := B.ends
  have sX : LCC10.Same C still X := fun e he => by
    obtain ⟨a, b, c, d, e', f⟩ := h0 e he
    exact ⟨a, b, c, d, e', f⟩
  have fC := fat_compact hC
  obtain ⟨R, hR, hb⟩ := ((fC.image placeL.continuous).isBounded).subset_ball_lt 0 0
  have A := world_pre (w := w) (mu := mu) hs k hD hne hR
  have gd := world_good (w := w) (mu := mu) hs hD hne
  have o : ∀ ξ ∈ fat C, (0 : Space) + (1 : ℝ) • place ξ ∈ Metric.ball 0 R := fun ξ h => by rw [zero_add, one_smul]; exact hb ⟨ξ, h, rfl⟩
  have J : ∀ {G : Rip k}, Smooth univ G → ∀ᶠ r : ℝ in 𝓝 0, ∀ ξ ∈ fat C, Ok (HH w mu s) 0 R G 1 r ξ ∧ ContinuousAt (dn w (noth k) (HH w mu s) 0 G 1 r) ξ := fun {G} S => by
    have ev := start_at (w := w) (K := noth k) 1 fC (fun _ _ => mem_univ _) isOpen_univ A S fun ξ h => ⟨o ξ h, gd _⟩
    have t : Tendsto (fun r : ℝ => ((1 : ℝ), r)) (𝓝 0) (𝓝 (1, 0)) := (by fun_prop : Continuous fun r : ℝ => ((1 : ℝ), r)).tendsto 0
    exact (t.eventually ev).mono fun r h ξ hξ => ⟨(h ξ hξ).1, (h ξ hξ).2.2⟩
  have small := (J S0).and (J SX)
  have F := fun {G : Rip k} (S : Smooth univ G) ξ (hξ : ξ ∈ fat C) => (first A S one_pos (o ξ hξ) (gd _) (mem_univ _)).mono_left (prod_mono_right (𝓝[≠] (0 : ℝ)) (nhdsWithin_le_nhds (s := fat C)))
  have cc := fun {G : Rip k} (S : Smooth univ G) => lim_cont (R := fun r ξ => (dn w (noth k) (HH w mu s) 0 G 1 r ξ - zer w (noth k) (HH w mu s) 0 1 ξ) / r) (F S)
  have sh : ∀ r, ((∀ ξ ∈ fat C, Ok (HH w mu s) 0 R still 1 r ξ ∧ ContinuousAt (dn w (noth k) (HH w mu s) 0 still 1 r) ξ) ∧ ∀ ξ ∈ fat C, Ok (HH w mu s) 0 R X 1 r ξ ∧ ContinuousAt (dn w (noth k) (HH w mu s) 0 X 1 r) ξ) →
      IntegrableOn (fun ξ => dn w (noth k) (HH w mu s) 0 X 1 r ξ - dn w (noth k) (HH w mu s) 0 still 1 r ξ) (fat C) ∧ shift w (noth k) (HH w mu s) still X r = ∫ ξ in fat C, (dn w (noth k) (HH w mu s) 0 X 1 r ξ - dn w (noth k) (HH w mu s) 0 still 1 r ξ) := fun r h => by
    have ci : IntegrableOn (fun ξ => dn w (noth k) (HH w mu s) 0 X 1 r ξ - dn w (noth k) (HH w mu s) 0 still 1 r ξ) (fat C) := ContinuousOn.integrableOn_compact fC fun ξ hξ => ((h.2 ξ hξ).2.sub (h.1 ξ hξ).2).continuousWithinAt
    have := shift_eq (w := w) (K := noth k) hC (fun _ _ => mem_univ _) A S0 SX sX one_pos (fun j e _ => by simp [still]) (fun ξ hξ => ⟨(h.1 ξ hξ).1, (h.2 ξ hξ).1⟩) ci
    rw [short_one, short_one, one_pow, one_mul] at this; exact ⟨ci, this⟩
  have dz : ∀ (G : Rip k) ξ, dn w (noth k) (HH w mu s) 0 G 1 0 ξ = zer w (noth k) (HH w mu s) 0 1 ξ := fun G ξ => by rw [zer_eq (G := G)]; simp [dn, pv]
  have s0 : shift w (noth k) (HH w mu s) still X 0 = 0 := by rw [(sh 0 small.self_of_nhds).2]; simp only [dz, sub_self, integral_zero]
  have t2 : Tendsto (fun r => ∫ ξ in fat C, ((dn w (noth k) (HH w mu s) 0 X 1 r ξ - zer w (noth k) (HH w mu s) 0 1 ξ) / r - (dn w (noth k) (HH w mu s) 0 still 1 r ξ - zer w (noth k) (HH w mu s) 0 1 ξ) / r)) (𝓝[≠] 0) (𝓝 (∫ ξ in fat C, (lnr w (noth k) (HH w mu s) 0 X 1 ξ - lnr w (noth k) (HH w mu s) 0 still 1 ξ))) := by
    refine sums_come (F := 𝓝[≠] (0 : ℝ)) (R := fun r ξ => (dn w (noth k) (HH w mu s) 0 X 1 r ξ - zer w (noth k) (HH w mu s) 0 1 ξ) / r - (dn w (noth k) (HH w mu s) 0 still 1 r ξ - zer w (noth k) (HH w mu s) 0 1 ξ) / r) fC ((cc SX).sub (cc S0)) (fun ξ hξ => (F SX ξ hξ).sub (F S0 ξ hξ)) ?_
    filter_upwards [small.filter_mono nhdsWithin_le_nhds] with r hr
    refine ((sh r hr).1.div_const r).congr (ae_of_all _ fun ξ => ?_); ring
  have zero : ∫ ξ in fat C, (lnr w (noth k) (HH w mu s) 0 X 1 ξ - lnr w (noth k) (HH w mu s) 0 still 1 ξ) = 0 := by
    have p : ∀ ξ, lnr w (noth k) (HH w mu s) 0 X 1 ξ - lnr w (noth k) (HH w mu s) 0 still 1 ξ = ∑ c, D c (Fx w mu s X c) ξ - ∑ c, D c (Fx w mu s still c) ξ := fun ξ => by rw [first_is_net hs hW SX, first_is_net hs hW S0]
    simp only [p]
    have cF : ∀ {G : Rip k}, Smooth univ G → ∀ c e, ContDiffAt ℝ 1 (Fx w mu s G c) e := fun {G} S c e => by
      refine ContDiffAt.of_le (n := ∞) ?_ (by simp)
      have ss := fun i j => cS S (e := e) trivial i j
      refine Fin.cases ?_ (fun m => ?_) c
      · exact contDiffAt_const
      · have o1 : ∀ {f : Event → ℝ}, ContDiffAt ℝ ∞ f e → ContDiffAt ℝ ∞ (fun e => on2 m (f e)) e := fun {f} h => by unfold on2; split_ifs; exacts [h, contDiffAt_const]
        have sn : ContDiffAt ℝ ∞ (fun e : Event => Real.sinh (kx w mu s * e 3)) e := (Real.contDiff_sinh.comp (contDiff_const.mul (contDiff_apply ℝ ℝ (3 : Fin 4)))).contDiffAt
        exact (contDiffAt_const.mul (contDiffAt_const.mul (sn.mul ((ss m 2).sub (o1 (ContDiffAt.sum fun i _ => ss i i)))))).add (o1 (contDiffAt_const.mul (S.u e trivial)))
    have offF : ∀ c, ∀ e ∉ C, Fx w mu s X c e = Fx w mu s (still : Rip k) c e := fun c e he => by
      obtain ⟨_, _, a, b, _⟩ := sX e he
      refine Fin.cases rfl (fun m => ?_) c
      simp only [Fx, Fin.cons_succ, tr, a, b]
    have n := net0 (F := Fx w mu s (still : Rip k)) (F' := Fx w mu s X) hC (fun c e _ => cF S0 c e) (fun c e _ => cF SX c e) offF
    rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun ξ hξ => ?_]
    · exact n.2
    · have hn : ξ ∉ C := fun h => hξ (fat_sub h)
      have oo : ∀ᶠ z in 𝓝 ξ, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds hn
      rw [sub_eq_zero]; exact Finset.sum_congr rfl fun c _ => D_near (oo.mono fun z hz => offF c z hz) c
  rw [zero] at t2
  rw [hasDerivAt_iff_tendsto_slope_zero]
  refine t2.congr' ?_
  filter_upwards [small.filter_mono nhdsWithin_le_nhds] with r hr
  rw [zero_add, s0, sub_zero, (sh r hr).2, smul_eq_mul, ← integral_const_mul]
  exact integral_congr_ae (ae_of_all _ fun ξ => by ring)
end world

theorem s7 : S7 := fun k w mu s hD hs hne => by
  let w' : Law := { w with Lam := -(8 * Real.pi * w.c.G * (w.par mu).W (fx w mu s)) }
  have A := world_pre (w := w') (mu := mu) hs k hD hne one_pos
  exact ⟨-(8 * Real.pi * w.c.G * (w.par mu).W (fx w mu s)), HH w' mu s, s • ax, rfl, b_norm hs, A.R0, A.N, A.h, A.Y, A.P, A.M, A.here, A.low, A.push, fun X B => world_rests (w := w') (mu := mu) hs hD hne rfl B⟩
end LCC10
