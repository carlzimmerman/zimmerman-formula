import OPR4_Static

/-!
# OPR4_PN: post-Newtonian orders of the static equations, the held clock's Helmholtz term (T3)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace OPR4
open BHS1.A5 BHS1.A6 HIL1 FEQ1 Filter Topology
open scoped ContDiff

/-- smooth static potentials on U. -/
def Pot (U : Set X) (f : X → ℝ) : Prop := ContDiffOn ℝ ∞ f U

/-! ## exp to second order with a continuous remainder -/

lemma exp_second : ∃ φ : ℝ → ℝ, ContinuousAt φ 0 ∧ φ 0 = 1 / 2 ∧ ∀ u, Real.exp u = 1 + u + u ^ 2 * φ u := by
  refine ⟨fun u => if u = 0 then 1 / 2 else (Real.exp u - 1 - u) / u ^ 2, ?_, by simp, fun u => ?_⟩
  · rw [continuousAt_iff_punctured_nhds]
    simp only [ite_true]
    have hz : Tendsto (fun u : ℝ => |u| * (4 / 18)) (𝓝[≠] 0) (𝓝 0) := by
      have : Continuous fun u : ℝ => |u| * (4 / 18) := by fun_prop
      simpa using (this.tendsto 0).mono_left nhdsWithin_le_nhds
    rw [tendsto_iff_dist_tendsto_zero]
    refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ hz
    have hb : ∀ᶠ u : ℝ in 𝓝[≠] 0, |u| ≤ 1 := by
      refine nhdsWithin_le_nhds ?_
      filter_upwards [Metric.ball_mem_nhds (0 : ℝ) one_pos] with u hu
      rw [mem_ball_zero_iff, Real.norm_eq_abs] at hu; exact hu.le
    filter_upwards [hb, self_mem_nhdsWithin] with u hu hu0
    have hu0 : u ≠ 0 := hu0
    have h := Real.exp_bound hu (n := 3) (by norm_num)
    simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h
    norm_num at h
    simp only [hu0, ite_false, Real.dist_eq]
    have e : (Real.exp u - 1 - u) / u ^ 2 - 1 / 2 = (Real.exp u - (1 + u + u ^ 2 / 2)) / u ^ 2 := by field_simp; ring
    rw [e, abs_div, abs_of_pos (by positivity : 0 < u ^ 2), div_le_iff₀ (by positivity)]
    have e3 : |u| ^ 3 = |u| * u ^ 2 := by rw [← sq_abs u]; ring
    rw [e3] at h
    linarith
  · by_cases h : u = 0
    · subst h; simp
    · simp only [h, ite_false]; field_simp; ring

/-! ## derivatives of linear combinations -/

section lin
variable {U : Set X} {f g : X → ℝ} {x : X}

lemma pd_lin (hU : IsOpen U) (hf : Pot U f) (hg : Pot U g) (hx : x ∈ U) (a b : ℝ) (i : Fin 4) :
    pd i (fun y => a * f y + b * g y) x = a * pd i f x + b * pd i g x := by
  rw [pdr_add ((diff_of_contDiffOn hU hf hx).const_mul a) ((diff_of_contDiffOn hU hg hx).const_mul b), pd_const_mul,
    pd_const_mul]

lemma pd2_lin (hU : IsOpen U) (hf : Pot U f) (hg : Pot U g) (hx : x ∈ U) (a b : ℝ) (i j : Fin 4) :
    pd i (fun y => pd j (fun y => a * f y + b * g y) y) x =
      a * pd i (fun y => pd j f y) x + b * pd i (fun y => pd j g y) x := by
  rw [pd_congr hU (fun y hy => pd_lin hU hf hg hy a b j) hx i]
  exact pd_lin hU (pd_contDiffOn hU hf j) (pd_contDiffOn hU hg j) hx a b i

lemma lap_lin (hU : IsOpen U) (hf : Pot U f) (hg : Pot U g) (hx : x ∈ U) (a b : ℝ) :
    lap (fun y => a * f y + b * g y) x = a * lap f x + b * lap g x := by
  simp only [lap_expand, pd2_lin hU hf hg hx]; ring

lemma pd_sq (hU : IsOpen U) (hf : Pot U f) (hx : x ∈ U) (i : Fin 4) :
    pd i (fun y => f y ^ 2) x = 2 * (f x * pd i f x) := by
  have e : (fun y => f y ^ 2) = fun y => f y * f y := funext fun y => sq (f y)
  have hd := diff_of_contDiffOn hU hf hx
  rw [e, pdr_mul hd hd]; ring

lemma lap_sq (hU : IsOpen U) (hf : Pot U f) (hx : x ∈ U) :
    lap (fun y => f y ^ 2) x = 2 * f x * lap f x + 2 * dot f f x := by
  have h : ∀ i : Fin 4, pd i (fun y => pd i (fun y => f y ^ 2) y) x =
      2 * (pd i f x * pd i f x + f x * pd i (fun y => pd i f y) x) := by
    intro i
    rw [pd_congr hU (fun y hy => pd_sq hU hf hy i) hx i, pd_const_mul,
      pdr_mul (diff_of_contDiffOn hU hf hx) (dpd hU hf hx i)]
  simp only [lap_expand, dot_expand, h]; ring

end lin

variable {U : Set X} {V N Z r Pi q : X → ℝ} {x : X}

lemma nE_eq (V N : X → ℝ) (ε : ℝ) : nE V N ε = fun y => (-ε) * V y + ε ^ 2 * N y := rfl
lemma zE_eq (gam : ℝ) (V Z : X → ℝ) (ε : ℝ) : zE gam V Z ε = fun y => (ε * gam) * V y + ε ^ 2 * Z y := rfl

lemma tendsto_split {f G : ℝ → ℝ} {a : ℝ} (hG : ContinuousAt G 0) (hf : ∀ ε : ℝ, ε ≠ 0 → f ε / ε ^ 2 = a / ε + G ε) :
    Tendsto (fun ε => f ε / ε ^ 2) (𝓝[≠] 0) (𝓝 0) ↔ a = 0 ∧ G 0 = 0 := by
  have hG' : Tendsto G (𝓝[≠] 0) (𝓝 (G 0)) := hG.tendsto.mono_left nhdsWithin_le_nhds
  have hi : Tendsto (fun ε : ℝ => ε) (𝓝[≠] 0) (𝓝 0) := nhdsWithin_le_nhds
  constructor
  · intro h
    have h1 : Tendsto (fun ε => ε * (f ε / ε ^ 2) - ε * G ε) (𝓝[≠] 0) (𝓝 (0 * 0 - 0 * G 0)) := (hi.mul h).sub (hi.mul hG')
    have h2 : Tendsto (fun _ : ℝ => a) (𝓝[≠] 0) (𝓝 (0 * 0 - 0 * G 0)) := by
      refine h1.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with ε hε
      have hε : ε ≠ 0 := hε
      rw [hf ε hε]; field_simp; ring
    have ha : a = 0 := by simpa using tendsto_nhds_unique tendsto_const_nhds h2
    refine ⟨ha, tendsto_nhds_unique hG' (h.congr' ?_)⟩
    filter_upwards [self_mem_nhdsWithin] with ε hε
    rw [hf ε hε, ha]; simp
  · rintro ⟨ha, h0⟩
    rw [h0] at hG'
    refine hG'.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with ε hε
    rw [hf ε hε, ha]; simp

theorem pn_00 (K mu gam : ℝ) (hU : IsOpen U) (hV : Pot U V) (hN : Pot U N) (hZ : Pot U Z) (hx : x ∈ U) :
    Filter.Tendsto (fun ε => E00 K mu (nE V N ε) (zE gam V Z ε) (rE r Pi ε) (pE q ε) x / ε ^ 2)
        (nhdsWithin 0 {0}ᶜ) (nhds 0) ↔ A1 K mu V r x = 0 ∧ A2 K mu gam V N r Pi q x = 0 := by
  obtain ⟨φ, hφ, hφ0, hexp⟩ := exp_second
  set nu : ℝ → ℝ := fun ε => -V x + ε * N x with hnu
  set zt : ℝ → ℝ := fun ε => gam * V x + ε * Z x with hzt
  set P : ℝ → ℝ := fun ε => φ (-(ε * nu ε)) with hP
  set S : ℝ → ℝ := fun ε => φ (2 * (ε * zt ε)) with hS
  set qq : ℝ → ℝ := fun ε => -nu ε + ε * (nu ε ^ 2 * P ε) with hqq
  set b : ℝ → ℝ := fun ε => K * (r x * (1 + ε * Pi x) + 3 * (ε * q x)) + mu ^ 2 * (qq ε * (1 + 2 * (ε * qq ε))) with hb
  set T : ℝ → ℝ := fun ε => 2 * zt ε + ε * (4 * zt ε ^ 2 * S ε) with hT
  set G : ℝ → ℝ := fun ε => lap N x - K * (r x * Pi x + 3 * q x) + mu ^ 2 * N x - mu ^ 2 * (nu ε ^ 2 * P ε) -
    2 * mu ^ 2 * qq ε ^ 2 + ((1 - gam) * dot V V x + ε * ((gam - 2) * dot V N x - dot V Z x) +
      ε ^ 2 * (dot N N x + dot N Z x)) - T ε * b ε with hG
  have cnu : Continuous nu := by fun_prop
  have czt : Continuous zt := by fun_prop
  have cP : ContinuousAt P 0 := by
    have h1 : ContinuousAt (fun ε => -(ε * nu ε)) 0 := by fun_prop
    exact ContinuousAt.comp (g := φ) (f := fun ε => -(ε * nu ε)) (by simpa using hφ) h1
  have cS : ContinuousAt S 0 := by
    have h1 : ContinuousAt (fun ε => 2 * (ε * zt ε)) 0 := by fun_prop
    exact ContinuousAt.comp (g := φ) (f := fun ε => 2 * (ε * zt ε)) (by simpa using hφ) h1
  have cq : ContinuousAt qq 0 := by fun_prop
  have cb : ContinuousAt b 0 := by fun_prop
  have cT : ContinuousAt T 0 := by fun_prop
  have cG : ContinuousAt G 0 := by fun_prop
  have hP0 : P 0 = 1 / 2 := by simp [hP, hφ0]
  have hG0 : G 0 = A2 K mu gam V N r Pi q x := by
    simp only [hG, hT, hb, hqq, hP0, hnu, hzt, A2]; ring
  rw [← hG0]
  refine (tendsto_split (a := -A1 K mu V r x) cG fun ε hε => ?_).trans (by rw [neg_eq_zero])
  have hn : nE V N ε x = ε * nu ε := by simp only [nE, hnu]; ring
  have hz : zE gam V Z ε x = ε * zt ε := by simp only [zE, hzt]; ring
  have hQ : Real.exp (-nE V N ε x) = 1 + ε * qq ε := by rw [hn, hexp]; simp only [hqq, hP]; ring
  have hE : Real.exp (2 * zE gam V Z ε x) = 1 + ε * T ε := by rw [hz, hexp]; simp only [hT, hS]; ring
  have hl : lap (nE V N ε) x = -ε * lap V x + ε ^ 2 * lap N x := lap_lin hU hV hN hx _ _
  have hdn : ∀ i, pd i (nE V N ε) x = -ε * pd i V x + ε ^ 2 * pd i N x := fun i => pd_lin hU hV hN hx _ _ i
  have hdz : ∀ i, pd i (zE gam V Z ε) x = ε * gam * pd i V x + ε ^ 2 * pd i Z x := fun i => pd_lin hU hV hZ hx _ _ i
  have cn : DifferentiableAt ℝ (nE V N ε) x :=
    ((diff_of_contDiffOn hU hV hx).const_mul (-ε)).add ((diff_of_contDiffOn hU hN hx).const_mul (ε ^ 2))
  have cz : DifferentiableAt ℝ (zE gam V Z ε) x :=
    ((diff_of_contDiffOn hU hV hx).const_mul (ε * gam)).add ((diff_of_contDiffOn hU hZ hx).const_mul (ε ^ 2))
  have hd : dot (nE V N ε) (fun y => nE V N ε y + zE gam V Z ε y) x = ε ^ 2 * ((1 - gam) * dot V V x +
      ε * ((gam - 2) * dot V N x - dot V Z x) + ε ^ 2 * (dot N N x + dot N Z x)) := by
    simp only [dot_expand, pdr_add cn cz, hdn, hdz]; ring
  unfold E00
  rw [hl, hd, hQ, hE]
  simp only [rE, pE, hG, A1]
  field_simp
  simp only [hb, hqq, hnu]
  ring

theorem pn_ij (K mu gam : ℝ) (hU : IsOpen U) (hV : Pot U V) (hN : Pot U N) (hZ : Pot U Z) (hx : x ∈ U) {i j : Fin 3}
    (hij : i ≠ j) :
    Filter.Tendsto (fun ε => Eij K mu (nE V N ε) (zE gam V Z ε) (rE r Pi ε) (pE q ε) i j x / ε)
        (nhdsWithin 0 {0}ᶜ) (nhds 0) ↔ (gam - 1) * pd i.succ (fun y => pd j.succ V y) x = 0 := by
  set vij := pd i.succ (fun y => pd j.succ V y) x with hvij
  set nij := pd i.succ (fun y => pd j.succ N y) x
  set zij := pd i.succ (fun y => pd j.succ Z y) x
  set nu : Fin 4 → ℝ → ℝ := fun k ε => -pd k V x + ε * pd k N x with hnu
  set zt : Fin 4 → ℝ → ℝ := fun k ε => gam * pd k V x + ε * pd k Z x with hzt
  set G : ℝ → ℝ := fun ε => -((gam - 1) * vij) + ε * (-(nij + zij) - nu i.succ ε * nu j.succ ε + zt i.succ ε * zt j.succ ε +
    nu i.succ ε * zt j.succ ε + zt i.succ ε * nu j.succ ε) with hG
  have cG : Continuous G := by fun_prop
  have hG' : Tendsto G (𝓝[≠] 0) (𝓝 (-((gam - 1) * vij))) := by
    have := (cG.tendsto 0).mono_left (nhdsWithin_le_nhds (s := {0}ᶜ))
    simpa [hG] using this
  have hE : (fun ε => Eij K mu (nE V N ε) (zE gam V Z ε) (rE r Pi ε) (pE q ε) i j x / ε) =ᶠ[𝓝[≠] 0] G := by
    filter_upwards [self_mem_nhdsWithin] with ε hε
    have hε : ε ≠ 0 := hε
    have hdn : ∀ i, pd i (nE V N ε) x = ε * nu i ε := fun i => (pd_lin hU hV hN hx _ _ i).trans (by simp only [hnu]; ring)
    have hdz : ∀ i, pd i (zE gam V Z ε) x = ε * zt i ε := fun i =>
      (pd_lin hU hV hZ hx _ _ i).trans (by simp only [hzt]; ring)
    have h2n : pd i.succ (fun y => pd j.succ (nE V N ε) y) x = -ε * vij + ε ^ 2 * nij := pd2_lin hU hV hN hx _ _ _ _
    have h2z : pd i.succ (fun y => pd j.succ (zE gam V Z ε) y) x = ε * gam * vij + ε ^ 2 * zij :=
      pd2_lin hU hV hZ hx _ _ _ _
    unfold Eij
    rw [h2n, h2z]
    simp only [hdn, hdz, hij, ite_false, hG]
    field_simp; ring
  rw [tendsto_congr' hE]
  constructor
  · intro h
    have := tendsto_nhds_unique hG' h
    linarith
  · intro h
    rw [h, neg_zero] at hG'; exact hG'

theorem A2_is_pnx1 (gam beta k2 k3 k4 : ℝ) (hU : IsOpen U) {P2 P3 P4 : X → ℝ} (hV : Pot U V)
    (h2 : Pot U P2) (h3 : Pot U P3) (h4 : Pot U P4) (hx : x ∈ U) (hP : lap V x = -(4 * Real.pi * r x))
    (e2 : lap P2 x = -(4 * Real.pi * (r x * V x))) (e3 : lap P3 x = -(4 * Real.pi * (r x * Pi x)))
    (e4 : lap P4 x = -(4 * Real.pi * q x)) :
    A2 (4 * Real.pi) 0 gam V (Nppn beta k2 k3 k4 V P2 P3 P4) r Pi q x =
      PNX1.eqGrad gam beta * dot V V x + PNX1.eqRU gam beta k2 * (r x * V x) + PNX1.eqRPi k3 * (r x * Pi x) +
        PNX1.eqP k4 * q x := by
  have hN : Nppn beta k2 k3 k4 V P2 P3 P4 = fun y => 1 * ((beta - 1) * V y ^ 2 + (-(k2 / 2)) * P2 y) +
      1 * ((-(k3 / 2)) * P3 y + (-(k4 / 2)) * P4 y) := by funext y; unfold Nppn; ring
  have c0 : Pot U (fun y => V y ^ 2) := ContDiffOn.pow hV 2
  have c1 : Pot U (fun y => (beta - 1) * V y ^ 2 + (-(k2 / 2)) * P2 y) :=
    (contDiffOn_const.mul c0).add (contDiffOn_const.mul h2)
  have c2 : Pot U (fun y => (-(k3 / 2)) * P3 y + (-(k4 / 2)) * P4 y) :=
    (contDiffOn_const.mul h3).add (contDiffOn_const.mul h4)
  have hl : lap (Nppn beta k2 k3 k4 V P2 P3 P4) x = (beta - 1) * (2 * V x * lap V x + 2 * dot V V x) -
      (k2 * lap P2 x + k3 * lap P3 x + k4 * lap P4 x) / 2 := by
    rw [hN, lap_lin hU c1 c2 hx, lap_lin hU c0 h2 hx, lap_lin hU h3 h4 hx, lap_sq hU hV hx]; ring
  unfold A2
  rw [hl, hP, e2, e3, e4]
  unfold PNX1.eqGrad PNX1.eqRU PNX1.eqRPi PNX1.eqP
  ring

theorem held_superpotential (K mu : ℝ) (hU : IsOpen U) {UN Y : X → ℝ} (h1 : Pot U UN) (h2 : Pot U Y)
    (hx : x ∈ U) (e1 : lap UN x = -(K * r x)) (e2 : lap Y x = 2 * UN x) :
    A1 K mu (fun y => UN y - mu ^ 2 / 2 * Y y) r x = -(mu ^ 4 / 2) * Y x := by
  have h : (fun y => UN y - mu ^ 2 / 2 * Y y) = fun y => 1 * UN y + (-(mu ^ 2 / 2)) * Y y := by funext y; ring
  unfold A1
  rw [h, lap_lin hU h1 h2 hx, e1, e2]; ring

theorem held_point_expansion {M mu r : ℝ} (hM : 0 ≤ M) (hr : 0 < r) (h1 : |mu * r| ≤ 1) :
    |M * Real.cos (mu * r) / r - (M / r - mu ^ 2 / 2 * (M * r))| ≤ 5 / 96 * M * mu ^ 4 * r ^ 3 := by
  have h := Real.cos_bound h1
  have e : M * Real.cos (mu * r) / r - (M / r - mu ^ 2 / 2 * (M * r)) =
      M / r * (Real.cos (mu * r) - (1 - (mu * r) ^ 2 / 2)) := by field_simp
  have e4 : |mu * r| ^ 4 = mu ^ 4 * r ^ 4 := by
    rw [show |mu * r| ^ 4 = (|mu * r| ^ 2) ^ 2 by ring, sq_abs]; ring
  rw [e, abs_mul, abs_of_nonneg (by positivity : 0 ≤ M / r)]
  calc M / r * |Real.cos (mu * r) - (1 - (mu * r) ^ 2 / 2)| ≤ M / r * (|mu * r| ^ 4 * (5 / 96)) := by gcongr
    _ = 5 / 96 * M * mu ^ 4 * r ^ 3 := by rw [e4]; field_simp

theorem held_not_ppn {M mu : ℝ} (hM : M ≠ 0) (hmu : 0 < mu) :
    ¬ ∃ a b : ℝ, ∀ r : ℝ, 0 < r → M * Real.cos (mu * r) / r = a / r + b / r ^ 2 := by
  rintro ⟨a, b, h⟩
  have hp := Real.pi_pos
  have key : ∀ r : ℝ, 0 < r → M * Real.cos (mu * r) * r = a * r + b := by
    intro r hr
    have := h r hr
    field_simp at this
    linarith
  have h1 := key (Real.pi / mu) (by positivity)
  have h2 := key (2 * Real.pi / mu) (by positivity)
  have h3 := key (2 * (2 * Real.pi) / mu) (by positivity)
  rw [show mu * (Real.pi / mu) = Real.pi by field_simp, Real.cos_pi] at h1
  rw [show mu * (2 * Real.pi / mu) = 2 * Real.pi by field_simp, Real.cos_two_pi] at h2
  rw [show mu * (2 * (2 * Real.pi) / mu) = 2 * Real.pi + 2 * Real.pi by field_simp; ring, Real.cos_add_two_pi,
    Real.cos_two_pi] at h3
  have hq : 0 < Real.pi / mu := by positivity
  have r2 : 2 * Real.pi / mu = 2 * (Real.pi / mu) := by ring
  have r3 : 2 * (2 * Real.pi) / mu = 4 * (Real.pi / mu) := by ring
  rw [r2] at h2
  rw [r3] at h3
  have e1 : (M - a) * (Real.pi / mu) = 0 := by linarith
  have e2 : M = a := by
    rcases mul_eq_zero.mp e1 with h | h
    · linarith
    · exact absurd h hq.ne'
  have e3 : b = 0 := by rw [← e2] at h2; linarith
  rw [← e2, e3] at h1
  have : M * (Real.pi / mu) = 0 := by linarith
  rcases mul_eq_zero.mp this with h | h
  · exact hM h
  · exact hq.ne' h

end OPR4
end
