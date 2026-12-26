import LCC10_S4
import LCC9_Ring
/-! S5: every standing wave of the clock's rate and the flux rings. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine pars carry_pos nb stiff_pos ratio inner_b dir_norm dir_self dir_smul big big_pos cw sw cw_t cw_x sw_t sw_x cw_lap cw_lap3 find sumsq)

section
variable {k : ℕ} {c : Par} {lam : ℝ} {b q : Space} {m : Fin k → ℝ} {J : Set ℝ} {d : ℝ} {A : ℝ → ℝ} {f : ℝ → Space} {G : Rip k}

/-! ### the heights are smooth in time -/
lemma pt_cd (θ : ℝ) : ContDiff ℝ ∞ (LCC4.pt q θ) := contDiff_pi.2 fun c => by
  refine Fin.cases ?_ (fun i => ?_) c
  · simp only [LCC4.pt, Fin.cons_zero]; exact contDiff_id
  · simp only [LCC4.pt, Fin.cons_succ]; exact contDiff_const
lemma pt_ph (hq : q ≠ 0) (θ t : ℝ) : phase q (LCC4.pt q θ t) = θ := by have := LCC4.pt_ph hq θ t; unfold LCC4.phase at this; exact this
lemma hA (hJ : IsOpen J) (hq : q ≠ 0) (S : Smooth J G) (W : Wave J q d A f G) : ∀ t ∈ J, ContDiffAt ℝ ∞ A t := fun t ht => by
  have h1 : ContDiffAt ℝ ∞ (fun t => G.a (LCC4.pt q (-d) t)) t := ContDiffAt.comp (g := G.a) (f := LCC4.pt q (-d)) t (S.a _ ht) (pt_cd _).contDiffAt
  refine h1.congr_of_eventuallyEq ?_
  filter_upwards [hJ.mem_nhds ht] with s hs
  rw [W.a _ (show (LCC4.pt q (-d) s) 0 ∈ J from hs), pt_ph hq]; simp [LCC4.pt]
lemma hf (hJ : IsOpen J) (hq : q ≠ 0) (S : Smooth J G) (W : Wave J q d A f G) : ∀ t ∈ J, ContDiffAt ℝ ∞ f t := fun t ht => by
  have h1 : ContDiffAt ℝ ∞ (fun t => G.p (LCC4.pt q (-d) t)) t := ContDiffAt.comp (g := G.p) (f := LCC4.pt q (-d)) t (S.p _ ht) (pt_cd _).contDiffAt
  refine h1.congr_of_eventuallyEq ?_
  filter_upwards [hJ.mem_nhds ht] with s hs
  rw [W.p _ (show (LCC4.pt q (-d) s) 0 ∈ J from hs), pt_ph hq]; simp [LCC4.pt]

/-! ### no charge moves, and the potential's slope is a slope -/
lemma still_charge (hJ : IsOpen J) (hq : q ≠ 0) (S : Smooth J G) (W : Wave J q d A f G) (H : ∀ e, e 0 ∈ J → spread G.p e = 0) : ∀ t ∈ J, ⟪q, f t⟫ = 0 := fun t ht => by
  obtain ⟨e, e0, ph⟩ := find hq d (Real.pi / 2) t
  have he : e 0 ∈ J := e0 ▸ ht
  have k := H e he
  have p : ∀ i : Fin 3, D i.succ (fun z => G.p z i) e = -(q i) * f t i := fun i => by
    rw [LCC9.near hJ (F' := cw q d fun t => f t i) (fun z hz => by rw [W.p z hz]; simp [cw]; ring) he, (cw_x (LCC9.h_i (hf hJ hq S W) i _ he) i).v, sw, ph, e0, Real.sin_pi_div_two, mul_one]
  unfold LCC9.spread at k; simp only [p, neg_mul, Finset.sum_neg_distrib, neg_eq_zero] at k
  rw [dot3]; exact k

/-- the slope of the potential points along q -/
lemma along (hJ : IsOpen J) (hq : q ≠ 0) (S : Smooth J G) {g : ℝ → Space} (cg : ∀ t ∈ J, ContDiffAt ℝ ∞ g t) (H : ∀ e, e 0 ∈ J → grad G.u e = Real.cos (phase q e + d) • g (e 0)) : ∀ t ∈ J, ∃ γ : ℝ, γ • q = g t := fun t ht => by
  obtain ⟨e, e0, ph⟩ := find hq d (Real.pi / 2) t
  have he : e 0 ∈ J := e0 ▸ ht
  have p : ∀ i j : Fin 3, D j.succ (D i.succ G.u) e = -(q j) * g t i := fun i j => by
    rw [LCC9.near hJ (F' := cw q d fun t => g t i) (fun z hz => by have := congrArg (fun v : Space => v i) (H z hz); simp only [LCC9.grad, PiLp.smul_apply, smul_eq_mul] at this; rw [this]; unfold cw; ring) he,
      (cw_x (LCC9.h_i cg i _ he) j).v, sw, ph, e0, Real.sin_pi_div_two, mul_one]
  have s : ∀ i j : Fin 3, q j * g t i = q i * g t j := fun i j => by have := D_comm (S.u e he) j.succ i.succ; rw [p, p] at this; linarith
  have q2 : ‖q‖ ^ 2 ≠ 0 := pow_ne_zero 2 (norm_ne_zero_iff.2 hq)
  refine ⟨(∑ j, q j * g t j) / ‖q‖ ^ 2, ?_⟩
  ext i
  simp only [PiLp.smul_apply, smul_eq_mul]
  rw [div_mul_eq_mul_div, div_eq_iff q2, ← sumsq, Finset.sum_mul, Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by linear_combination (exp := 1) -(q j) * s i j

/-- how the flux leans on the clock's rate -/
noncomputable def ln (c : Par) (b q : Space) : Space := (-(‖b‖ * side b q) / big c b q) • dir b + (‖b‖ * ⟪q, dir b⟫ / big c b q) • (q - ⟪q, dir b⟫ • dir b)

lemma lean_on (hb : b ≠ 0) {γ α : ℝ} {v : Space} (ch : ⟪q, v⟫ = 0) (g : γ • q = α • b + (stiff c ‖b‖ * ⟪v, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (v - ⟪v, dir b⟫ • dir b)) :
    big c b q * ⟪v, dir b⟫ = -(‖b‖ * side b q) * α ∧ γ * side b q = -(‖b‖ / carry c ‖b‖ * ⟪v, dir b⟫ * ⟪q, dir b⟫) ∧ γ * ⟪q, dir b⟫ = ‖b‖ * α + stiff c ‖b‖ * ⟪v, dir b⟫ ∧ (‖b‖ / carry c ‖b‖) • (v - ⟪v, dir b⟫ • dir b) = γ • (q - ⟪q, dir b⟫ • dir b) := by
  have bn : α • b = (‖b‖ * α) • dir b := by conv_lhs => rw [← dir_smul hb, smul_smul, mul_comm]
  rw [bn] at g
  have a := congrArg (fun x : Space => ⟪x, dir b⟫) g
  have b' := congrArg (fun x : Space => ⟪q, x⟫) g
  simp only [inner_add_left, inner_sub_left, inner_add_right, inner_sub_right, real_inner_smul_left, real_inner_smul_right, ch, real_inner_self_eq_norm_sq, dir_norm hb, one_pow, mul_one] at a b'
  have a' : γ * ⟪q, dir b⟫ = ‖b‖ * α + stiff c ‖b‖ * ⟪v, dir b⟫ := by linarith
  have e : γ * side b q = -(‖b‖ / carry c ‖b‖ * ⟪v, dir b⟫ * ⟪q, dir b⟫) := by
    unfold LCC9.side; linear_combination (exp := 1) b' - ⟪q, dir b⟫ * a'
  refine ⟨?_, e, a', ?_⟩
  · unfold LCC9.big; unfold LCC9.side at e ⊢
    linear_combination (exp := 1) ⟪q, dir b⟫ * e - (‖q‖ ^ 2 - ⟪q, dir b⟫ ^ 2) * a'
  · have : (‖b‖ / carry c ‖b‖) • (v - ⟪v, dir b⟫ • dir b) = γ • q - (γ * ⟪q, dir b⟫) • dir b := by rw [g, a']; module
    rw [this]; module

lemma lean_all (hb : b ≠ 0) (hs : 0 < side b q) {γ α : ℝ} {v : Space} (ch : ⟪q, v⟫ = 0) (g : γ • q = α • b + (stiff c ‖b‖ * ⟪v, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (v - ⟪v, dir b⟫ • dir b)) : v = α • ln c b q := by
  obtain ⟨h1, h2, _, h4⟩ := lean_on hb ch g
  have B := (big_pos (c := c) hb hs).ne'
  have r0 : ‖b‖ / carry c ‖b‖ ≠ 0 := (div_pos (nb hb) (carry_pos c (nb hb))).ne'
  set r := ‖b‖ / carry c ‖b‖
  have x : ⟪v, dir b⟫ = -(‖b‖ * side b q) / big c b q * α := by field_simp; linarith
  have y : γ = r * (‖b‖ * ⟪q, dir b⟫ / big c b q * α) := by
    refine mul_right_cancel₀ hs.ne' (h2.trans ?_); rw [x]; ring
  have z : v - ⟪v, dir b⟫ • dir b = (‖b‖ * ⟪q, dir b⟫ / big c b q * α) • (q - ⟪q, dir b⟫ • dir b) := by
    have := congrArg (fun w : Space => r⁻¹ • w) h4
    simp only [smul_smul, inv_mul_cancel₀ r0, one_smul] at this
    rw [this, y]; congr 1; field_simp
  have : v = ⟪v, dir b⟫ • dir b + (v - ⟪v, dir b⟫ • dir b) := by abel
  rw [this, z, x]; unfold ln; module

/-! ### the clock's equation -/
lemma tick (hl : 1 + 3 * lam / 2 ≠ 0) (hJ : IsOpen J) (hb : b ≠ 0) (hq : q ≠ 0) (S : Smooth J G) (W : Wave J q d A f G) (O : Obeys c lam b m J G) : ∀ t ∈ J,
    8 * Real.pi * c.G * ‖b‖ * deriv (deriv fun t => ⟪f t, dir b⟫) t = weak lam * ‖q‖ ^ 4 * A t := fun t ht => by
  obtain ⟨e, e0, ph⟩ := find hq d 0 t
  have he : e 0 ∈ J := e0 ▸ ht
  have cA := hA hJ hq S W
  have cF : ∀ t ∈ J, ContDiffAt ℝ ∞ (fun t => ⟪f t, dir b⟫) t := fun t ht => (hf hJ hq S W t ht).inner ℝ contDiffAt_const
  have cw0 : ∀ φ : ℝ → ℝ, cw q d φ e = φ t := fun φ => by unfold LCC9.cw; rw [ph, e0, Real.cos_zero, mul_one]
  -- the flux, twice in time
  have b0 : ∀ z, z 0 ∈ J → bent G z = 16 * Real.pi * c.G * ‖b‖ * cw q d (fun t => ⟪f t, dir b⟫) z := fun z hz => by
    rw [O.clock z hz, W.p z hz, real_inner_smul_left, real_inner_comm, inner_b hb]; unfold LCC9.cw; ring
  have dF : ∀ t ∈ J, HasDerivAt (fun t => ⟪f t, dir b⟫) (deriv (fun t => ⟪f t, dir b⟫) t) t ∧ HasDerivAt (deriv fun t => ⟪f t, dir b⟫) (deriv (deriv fun t => ⟪f t, dir b⟫) t) t := fun t ht =>
    ⟨((cF t ht).differentiableAt (by simp)).hasDerivAt, ((cd_deriv ((cF t ht).of_le LCC9.two_le_inf)).differentiableAt (by simp)).hasDerivAt⟩
  have b1 : ∀ z, z 0 ∈ J → D 0 (bent G) z = 16 * Real.pi * c.G * ‖b‖ * cw q d (deriv fun t => ⟪f t, dir b⟫) z := fun z hz => by
    rw [LCC9.near hJ b0 hz]; exact ((cw_t (dF _ hz).1).cmul _).v
  have b2 : D 0 (D 0 (bent G)) e = 16 * Real.pi * c.G * ‖b‖ * deriv (deriv fun t => ⟪f t, dir b⟫) t := by
    rw [LCC9.near hJ b1 he, ((cw_t (dF _ he).2).cmul _).v, cw0]
  -- the swelling
  have sw := fun (z : Event) (hz : z 0 ∈ J) => csw S hz
  have dA : ∀ t ∈ J, DifferentiableAt ℝ A t := fun t ht => (cA t ht).differentiableAt (by simp)
  have s0 : ∀ z, z 0 ∈ J → D 0 (swell G) z = cw q d (fun t => -(‖q‖ ^ 2) / (1 + 3 * lam / 2) * A t) z := fun z hz => by
    have h1 := swell_t S O hz
    rw [cw_lap3 hJ dA W.a z hz] at h1
    rw [eq_div_of_mul_eq hl h1]; unfold LCC9.cw; ring
  have s1 : D 0 (lap (swell G)) e = ∑ i : Fin 3, D i.succ (D i.succ (D 0 (swell G))) e := by
    have h : D 0 (lap (swell G)) e = ∑ i : Fin 3, D 0 (D i.succ (D i.succ (swell G))) e := (HasD.sum Finset.univ fun i : Fin 3 => HasD.of (D_cd' (D_cd' (sw e he) i.succ (n := ∞) (by simp)) i.succ (by simp))).v
    rw [h]; exact Finset.sum_congr rfl fun i _ => by rw [(D3 hJ sw he 0 i.succ i.succ).2, (D3 hJ sw he i.succ 0 i.succ).1]
  have s2 : D 0 (D 0 (bent G)) e = 2 * lam * (∑ i : Fin 3, D i.succ (D i.succ (D 0 (swell G))) e) := by
    rw [LCC9.near hJ (F' := fun z => 2 * lam * lap (swell G) z) (fun z hz => bent_t hJ S O hz) he, ← s1]
    exact ((HasD.of (ContDiffAt.sum fun i _ => D_cd' (D_cd' (sw e he) i.succ (n := ∞) (by simp)) i.succ (n := ∞) (by simp))).cmul _).v
  have s3 : ∀ i : Fin 3, D i.succ (D i.succ (D 0 (swell G))) e = -(q i * q i) * (-(‖q‖ ^ 2) / (1 + 3 * lam / 2) * A t) := fun i => by
    rw [cw_lap hJ (fun t ht => (dA t ht).const_mul _) s0 i i e he, cw0]
  rw [b2] at s2; simp only [s3, ← Finset.sum_mul, Finset.sum_neg_distrib, sumsq] at s2
  unfold weak
  have : lam / (1 + 3 * lam / 2) * ‖q‖ ^ 4 * A t = lam * (-‖q‖ ^ 2 * (-‖q‖ ^ 2 / (1 + 3 * lam / 2) * A t)) := by ring
  rw [this]; linarith

lemma om_eq (hb : b ≠ 0) (hs : 0 < side b q) : om c lam b q = big c b q * (weak lam * ‖q‖ ^ 4) / (8 * Real.pi * c.G * ‖b‖ ^ 2 * side b q) := by
  have p := (carry_pos c (nb hb)).ne'; have n := (nb hb).ne'; have s := hs.ne'; have g := c.hG.ne'; have := Real.pi_pos.ne'
  unfold om LCC9.big; field_simp; ring
lemma weak_pos (hl : 0 < lam) : 0 < weak lam := by unfold weak; positivity
lemma om_pos (hl : 0 < lam) (hb : b ≠ 0) (hs : 0 < side b q) : 0 < om c lam b q := by
  have := big_pos (c := c) hb hs; have := nb hb; have := c.hG; have := Real.pi_pos; have := weak_pos hl
  have : 0 < ‖q‖ := norm_pos_iff.2 (LCC9.side_ne hs)
  rw [om_eq hb hs]; positivity

/-- the slope of the potential, with crests across q -/
lemma pushed (hJ : IsOpen J) (hq : q ≠ 0) (S : Smooth J G) (W : Wave J q d A f G) (O : Obeys c lam b m J G) : ∀ t ∈ J, ∃ γ : ℝ, γ • q = A t • b + (stiff c ‖b‖ * ⟪f t, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (f t - ⟪f t, dir b⟫ • dir b) := by
  have cA := hA hJ hq S W; have cf := hf hJ hq S W
  have cn : ∀ t ∈ J, ContDiffAt ℝ ∞ (fun t => ⟪f t, dir b⟫) t := fun t ht => (cf t ht).inner ℝ contDiffAt_const
  refine along (d := d) hJ hq S (g := fun t => A t • b + (stiff c ‖b‖ * ⟪f t, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (f t - ⟪f t, dir b⟫ • dir b)) (fun t ht => ?_) fun e he => ?_
  · exact ((ContDiffAt.fun_smul (cA t ht) contDiffAt_const).add (ContDiffAt.fun_smul (contDiffAt_const.mul (cn t ht)) contDiffAt_const)).add (ContDiffAt.fun_smul contDiffAt_const ((cf t ht).sub (ContDiffAt.fun_smul (cn t ht) contDiffAt_const)))
  · rw [O.push e he, W.a e he, W.p e he, real_inner_smul_left]; module

theorem s5 : S5 := ⟨fun k c lam b q m J d A f G _ hl hb hq hJ hc S W O => by
  have l0 : 1 + 3 * lam / 2 ≠ 0 := by positivity
  have ch := still_charge hJ hq S W O.charge
  have pu := pushed hJ hq S W O
  have tk := tick l0 hJ hb hq S W O
  have cA := hA hJ hq S W
  have hG := c.hG; have hpi := Real.pi_pos; have n0 := nb hb
  refine ⟨fun hs => ?_, fun hs t ht => ?_⟩
  · have B := big_pos (c := c) hb hs
    have w0 := om_pos (c := c) hl hb hs
    have ring : ∀ t ∈ J, deriv (deriv A) t = -(om c lam b q * A t) := fun t ht => by
      have e : (fun t => ⟪f t, dir b⟫) =ᶠ[𝓝 t] fun t => -(‖b‖ * side b q) / big c b q * A t := by
        filter_upwards [hJ.mem_nhds ht] with z hz
        obtain ⟨γ, g⟩ := pu z hz
        have := (lean_on hb (ch z hz) g).1
        field_simp; linarith
      have e' : deriv (fun t => ⟪f t, dir b⟫) =ᶠ[𝓝 t] fun t => -(‖b‖ * side b q) / big c b q * deriv A t := by
        refine e.deriv.trans ?_
        filter_upwards [hJ.mem_nhds ht] with z hz
        exact (((cA z hz).differentiableAt (by simp)).hasDerivAt.const_mul _).deriv
      have k := tk t ht
      rw [e'.deriv_eq, ((((cd_deriv ((cA t ht).of_le LCC9.two_le_inf)).differentiableAt (by simp)).hasDerivAt).const_mul _).deriv] at k
      rw [om_eq hb hs]
      field_simp at k ⊢
      linarith
    refine ⟨w0, ring, fun t ht t' ht' => ?_, ln c b q, fun t ht => ?_⟩
    · have dA : ∀ t ∈ J, HasDerivAt A (deriv A t) t ∧ HasDerivAt (deriv A) (deriv (deriv A) t) t := fun t ht =>
        ⟨((cA t ht).differentiableAt (by simp)).hasDerivAt, ((cd_deriv ((cA t ht).of_le LCC9.two_le_inf)).differentiableAt (by simp)).hasDerivAt⟩
      have k := LCC9.kept hJ hc dA ring t ht t' ht'
      have : om c lam b q * A t ^ 2 ≤ om c lam b q * (A t' ^ 2 + deriv A t' ^ 2 / om c lam b q) := by
        rw [mul_add, mul_div_cancel₀ _ w0.ne']; nlinarith [sq_nonneg (deriv A t)]
      exact le_of_mul_le_mul_left this w0
    · obtain ⟨γ, g⟩ := pu t ht; exact lean_all hb hs (ch t ht) g
  · have q2 : 0 < ‖q‖ := norm_pos_iff.2 hq
    have k0 : ⟪q, dir b⟫ ≠ 0 := fun z => by unfold LCC9.side at hs; rw [z] at hs; simp at hs; exact hq hs
    have r0 : 0 < ‖b‖ / carry c ‖b‖ := div_pos n0 (carry_pos c n0)
    have hn : ∀ t ∈ J, ⟪f t, dir b⟫ = 0 := fun t ht => by
      obtain ⟨γ, g⟩ := pu t ht
      have := (lean_on hb (ch t ht) g).1
      rw [hs, mul_zero, neg_zero, zero_mul, LCC9.big, hs, mul_zero, zero_add] at this
      exact (mul_eq_zero.1 this).resolve_left (mul_pos r0 (by positivity)).ne'
    have A0 : A t = 0 := by
      have k := tk t ht
      have z : (fun t => ⟪f t, dir b⟫) =ᶠ[𝓝 t] fun _ => 0 := by filter_upwards [hJ.mem_nhds ht] with z hz using hn z hz
      have z' : deriv (fun t => ⟪f t, dir b⟫) =ᶠ[𝓝 t] fun _ => 0 := z.deriv.trans (by simp)
      rw [z'.deriv_eq, deriv_const, mul_zero] at k
      exact (mul_eq_zero.1 k.symm).resolve_left (mul_pos (weak_pos hl) (by positivity)).ne'
    refine ⟨A0, ?_⟩
    obtain ⟨γ, g⟩ := pu t ht
    obtain ⟨_, _, h3, h4⟩ := lean_on hb (ch t ht) g
    rw [A0, hn t ht, mul_zero, mul_zero, add_zero] at h3
    rw [(mul_eq_zero.1 h3).resolve_right k0, hn t ht, zero_smul, zero_smul, sub_zero] at h4
    exact (smul_eq_zero.1 h4).resolve_left r0.ne',
  fun c lam b q hl hb hs => by
    have p := (carry_pos c (nb hb)).ne'; have n := (nb hb).ne'; have s := hs.ne'; have g := c.hG.ne'; have := Real.pi_pos.ne'
    have e : (fun l : ℝ => (⟪q, dir b⟫ ^ 2 + carry c ‖b‖ * stiff c ‖b‖ / ‖b‖ * side b q) * (l ^ 2 + weak lam * ‖q‖ ^ 4 / (8 * Real.pi * c.G * carry c ‖b‖ * ‖b‖ * side b q))) =ᶠ[𝓝[>] 0] fun l => l ^ 4 * LCC9.om2 c (weak lam) b (l⁻¹ • q) := by
      filter_upwards [self_mem_nhdsWithin] with l hl
      have l0 : (l : ℝ) ≠ 0 := (show (0 : ℝ) < l from hl).ne'
      have a1 : side b (l⁻¹ • q) = l⁻¹ ^ 2 * side b q := by unfold LCC9.side; rw [norm_smul, real_inner_smul_left, mul_pow, Real.norm_eq_abs, sq_abs]; ring
      have a2 : ‖l⁻¹ • q‖ ^ 4 = l⁻¹ ^ 4 * ‖q‖ ^ 4 := by rw [norm_smul, mul_pow, Real.norm_eq_abs, show 4 = 2 * 2 from rfl, pow_mul, sq_abs, ← pow_mul]
      unfold LCC9.om2; rw [a1, a2, real_inner_smul_left]; field_simp
    refine Tendsto.congr' e ?_
    have : Continuous fun l : ℝ => (⟪q, dir b⟫ ^ 2 + carry c ‖b‖ * stiff c ‖b‖ / ‖b‖ * side b q) * (l ^ 2 + weak lam * ‖q‖ ^ 4 / (8 * Real.pi * c.G * carry c ‖b‖ * ‖b‖ * side b q)) := by fun_prop
    have t := this.tendsto 0
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, zero_add] at t
    exact t.mono_left nhdsWithin_le_nhds⟩
end
end LCC10
