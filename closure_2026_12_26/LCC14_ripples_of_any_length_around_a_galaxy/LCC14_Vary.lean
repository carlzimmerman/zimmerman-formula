import LCC14_Read
import LCC14_One
/-! From "the action allows it" to an equation: the two-sided form of the ripple's action sums to nothing against every change. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G X : Rip k} {e : Event} {t : ℝ}

/-! ### sums of ripples are ripples -/
section
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F F' : Event → E}
lemma Jump.add (h : Jump Z J F) (h' : Jump Z J F') (t : ℝ) : Jump Z J fun e => F e + t • F' e :=
  ⟨fun e he hz => (h.1 e he hz).add ((h'.1 e he hz).const_smul t), fun C hC cC => by
    obtain ⟨B, b⟩ := h.2 C hC cC; obtain ⟨B', b'⟩ := h'.2 C hC cC
    exact ⟨B + |t| * B', fun e he => (norm_add_le _ _).trans (add_le_add (b e he) (by rw [norm_smul, Real.norm_eq_abs]; exact mul_le_mul_of_nonneg_left (b' e he) (abs_nonneg _)))⟩⟩
lemma Kink.add (oJ : IsOpen J) (h : Kink Z J F) (h' : Kink Z J F') (t : ℝ) : Kink Z J fun e => F e + t • F' e :=
  .of oJ (fun e he hz => (h.1 e he hz).add ((h'.1 e he hz).const_smul t)) fun e he => (h.lat oJ he).add ((h'.lat oJ he).smul t)
lemma Soft.add (oJ : IsOpen J) (h : Soft Z J F) (h' : Soft Z J F') (t : ℝ) : Soft Z J fun e => F e + t • F' e := by
  refine .of oJ (fun e he hz => (h.1 e he hz).add ((h'.1 e he hz).const_smul t)) (fun e he => (h.2.1 e he).add ((h'.2.1 e he).const_smul t)) fun e he => ?_
  refine ((h.slat oJ he).add ((h'.slat oJ he).smul t)).congr ?_
  filter_upwards [(isOpen_time oJ).mem_nhds he] with y hy
  exact ((h.2.1 y hy).hasFDerivAt.add ((h'.2.1 y hy).hasFDerivAt.const_smul t)).fderiv
end

/-- a place of no volume lies next to others -/
lemma near_off (h : volume Z = 0) (x : Space) {ε : ℝ} (h0 : 0 < ε) : ∃ y, y ∉ Z ∧ ‖y - x‖ < ε := by
  by_contra k; push Not at k
  have : Metric.ball x ε ⊆ Z := fun y hy => by by_contra q; exact absurd (mem_ball_iff_norm.1 hy) (not_lt.2 (k y q))
  exact absurd (measure_mono_null this h) (Metric.measure_ball_pos volume x h0).ne'
lemma emb_norm' (v : Space) : ‖emb v‖ ≤ ‖v‖ := by
  rw [pi_norm_le_iff_of_nonneg (norm_nonneg _)]; intro c
  refine Fin.cases ?_ (fun i => ?_) c
  · rw [LCC4.emb_zero]; simp
  · rw [LCC4.emb_succ]; exact PiLp.norm_apply_le v i
/-- how fast F changes in time at Z is no more than what it is off Z, close by -/
lemma edge_slope (hZ : volume Z = 0) {F : Event → ℝ} {B δ : ℝ} (d0 : 0 < δ) (h : ∀ y, ‖y - e‖ < δ → place y ∉ Z → DifferentiableAt ℝ F y ∧ |D 0 F y| ≤ B) (hd : DifferentiableAt ℝ F e) : |D 0 F e| ≤ B := by
  refine le_of_forall_pos_le_add fun ε ε0 => ?_
  have o := hd.hasFDerivAt.isLittleO.def (c := ε / 3) (by positivity)
  obtain ⟨δ', δ0', k⟩ := Metric.eventually_nhds_iff.1 o
  set h1 := min δ δ' / 4 with hh
  have h0 : 0 < h1 := by positivity
  have hd1 : h1 ≤ δ / 4 := by rw [hh]; gcongr; exact min_le_left _ _
  have hd2 : h1 ≤ δ' / 4 := by rw [hh]; gcongr; exact min_le_right _ _
  obtain ⟨x, hx, nx⟩ := near_off hZ (place e) (show 0 < h1 by positivity)
  set y : ℝ → Event := fun τ => e + emb (x - place e) + τ • Pi.single 0 1 with hy
  have py : ∀ τ, place (y τ) = x := fun τ => by
    ext i; simp [hy, place, LCC4.emb_succ]
  have ny : ∀ τ, |τ| ≤ h1 → ‖y τ - e‖ < 2 * h1 := fun τ hτ => by
    have : y τ - e = emb (x - place e) + τ • Pi.single 0 1 := by simp only [hy]; abel
    rw [this]
    refine (norm_add_le _ _).trans_lt ?_
    rw [norm_smul, single1, mul_one, Real.norm_eq_abs]; linarith [emb_norm' (x - place e)]
  have mv : |F (y h1) - F (y 0)| ≤ B * h1 := by
    have der : ∀ τ ∈ Icc 0 h1, HasDerivWithinAt (fun τ => F (y τ)) (D 0 F (y τ)) (Icc 0 h1) τ := fun τ hτ => by
      have a := (h (y τ) (by have := ny τ (abs_le.2 ⟨by linarith [hτ.1], hτ.2⟩); linarith) (by rw [py]; exact hx)).1
      have b : HasDerivAt y (Pi.single 0 1) τ := (((hasDerivAt_id τ).smul_const (Pi.single 0 1 : Event)).const_add (e + emb (x - place e))).congr_deriv (one_smul _ _)
      exact (a.hasFDerivAt.comp_hasDerivAt τ b).hasDerivWithinAt
    have := (convex_Icc (0 : ℝ) h1).norm_image_sub_le_of_norm_hasDerivWithin_le der (fun τ hτ => (h (y τ) (by have := ny τ (abs_le.2 ⟨by linarith [hτ.1], hτ.2⟩); linarith) (by rw [py]; exact hx)).2) (left_mem_Icc.2 h0.le) (right_mem_Icc.2 h0.le)
    simpa [abs_of_pos h0] using this
  have e1 := k (y := y h1) (by rw [dist_eq_norm]; have := ny h1 (by rw [abs_of_pos h0]); linarith)
  have e2 := k (y := y 0) (by rw [dist_eq_norm]; have := ny 0 (by simpa using h0.le); linarith)
  have n1 := ny h1 (by rw [abs_of_pos h0]); have n2 := ny 0 (by simpa using h0.le)
  rw [Real.norm_eq_abs] at e1 e2
  have L : fderiv ℝ F e (y h1 - e) - fderiv ℝ F e (y 0 - e) = h1 * D 0 F e := by
    rw [← map_sub, show y h1 - e - (y 0 - e) = h1 • (Pi.single 0 1 : Event) by simp only [hy]; module, map_smul]; rfl
  have m1 : ε / 3 * ‖y h1 - e‖ ≤ ε / 3 * (2 * h1) := by gcongr
  have m2 : ε / 3 * ‖y 0 - e‖ ≤ ε / 3 * h1 := by
    gcongr
    have : y 0 - e = emb (x - place e) := by simp only [hy]; module
    rw [this]; exact (emb_norm' _).trans nx.le
  have fin : |h1 * D 0 F e| ≤ h1 * (B + ε) := by
    rw [← L]; rw [abs_le] at *; constructor <;> nlinarith [e1.1, e1.2, e2.1, e2.2, mv.1, mv.2]
  rw [abs_mul, abs_of_pos h0] at fin
  exact le_of_mul_le_mul_left fin h0

/-- so a slope in time that is bounded off Z is bounded -/
lemma Jump.slope0 (hZ : volume Z = 0) (oJ : IsOpen J) {F : Event → ℝ} (a : ∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) (h : ∀ C ⊆ {e : Event | e 0 ∈ J}, IsCompact C → ∃ B, ∀ e ∈ C, place e ∉ Z → |D 0 F e| ≤ B) : Jump Z J (D 0 F) := by
  refine ⟨fun e he hz => LCC10.D_cd' (a e he hz) 0 (by simp), fun C hC cC => ?_⟩
  -- a little more than C
  obtain ⟨δ, d0, hδ⟩ := cC.exists_cthickening_subset_open (isOpen_time oJ) hC
  obtain ⟨B, b⟩ := h _ hδ cC.cthickening
  refine ⟨max 0 B, fun e he => ?_⟩
  by_cases hd : DifferentiableAt ℝ F e
  · refine edge_slope hZ d0 (fun y hy hz => ?_) hd
    have my : y ∈ Metric.cthickening δ C := Metric.mem_cthickening_of_dist_le y e δ C he (by rw [dist_eq_norm]; exact hy.le)
    exact ⟨(a y (hδ my) hz).differentiableAt (by simp), le_max_of_le_right (b y my hz)⟩
  · have : D 0 F e = 0 := by unfold LCC2.D; rw [fderiv_zero_of_not_differentiableAt hd]; rfl
    rw [this]; simp
lemma Jump.time (hZ : volume Z = 0) (oJ : IsOpen J) {F F' : Event → ℝ} (a : ∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) (a' : ∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F' e) (h : Jump Z J (D 0 F)) (h' : Jump Z J (D 0 F')) (t : ℝ) :
    Jump Z J (D 0 fun e => F e + t * F' e) := by
  refine Jump.slope0 hZ oJ (fun e he hz => (a e he hz).add (contDiffAt_const.mul (a' e he hz))) fun C hC cC => ?_
  obtain ⟨B, b⟩ := h.2 C hC cC; obtain ⟨B', b'⟩ := h'.2 C hC cC
  refine ⟨B + |t| * B', fun e he hz => ?_⟩
  rw [((HasD.of (c := 0) (a e (hC he) hz)).add ((HasD.of (a' e (hC he) hz)).cmul t)).v]
  refine (abs_add_le _ _).trans (add_le_add (b e he) ?_)
  rw [abs_mul]; exact mul_le_mul_of_nonneg_left (b' e he) (abs_nonneg _)

lemma Jump.toLp {F : Event → Fin 3 → ℝ} (h : ∀ i, Jump Z J fun e => F e i) : Jump Z J fun e => (WithLp.toLp 2 (F e) : Space) := by
  refine ⟨fun e he hz => (contDiffAt_piLp 2).2 fun i => (h i).1 e he hz, fun C hC cC => ?_⟩
  choose B b using fun i => (h i).2 C hC cC
  refine ⟨∑ i, B i, fun e he => ?_⟩
  have : (WithLp.toLp 2 (F e) : Space) = ∑ i, F e i • EuclideanSpace.single i (1 : ℝ) := by ext j; simp [Finset.sum_apply, Pi.single_apply]
  change ‖(WithLp.toLp 2 (F e) : Space)‖ ≤ _
  rw [this]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
  rw [norm_smul]; simpa using b i e he
theorem Fair.plus (hZ : volume Z = 0) (oJ : IsOpen J) (h : Fair Z J G) (h' : Fair Z J X) (t : ℝ) : Fair Z J (plus G X t) where
  a := h.a.add oJ h'.a t
  d := h.d.add oJ h'.d t
  s := h.s.add oJ h'.s t
  b := h.b.add oJ h'.b t
  l := h.l.add oJ h'.l t
  u := h.u.add oJ h'.u t
  p := h.p.add h'.p t
  x j := (h.x j).add (h'.x j) t
  v j := Jump.toLp fun i => by
    have a := (h.x j).i i; have a' := (h'.x j).i i
    exact Jump.time hZ oJ a.1 a'.1 ((h.v j).i i) ((h'.v j).i i) t
  sym e he i j := by change G.s e i j + t * X.s e i j = G.s e j i + t * X.s e j i; rw [h.sym e he, h'.sym e he]
  even e he := by change ∑ i, (G.s e i i + t * X.s e i i) = 0; rw [Finset.sum_add_distrib, ← Finset.mul_sum, h.even e he, h'.even e he]; ring

/-! ### the two-sided form -/
noncomputable def act (c : Par) (K : Fin k → Kind) (S : Rest) (G : Rip k) (e : Event) : ℝ := moving c K S G e - holding c K S G e
noncomputable def two (c : Par) (K : Fin k → Kind) (S : Rest) (G X : Rip k) (e : Event) : ℝ := pol (QQ c K S (place e)) (jt G e) (jt X e) - 4 / 3 * (S.n (place e) * S.f (place e) ^ 5) * (swell S G e * swell S X e) / kpi c

section
variable (hS : Home c K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (hX : Fair Z J X)
include hS oJ hG hX
lemma jt_plus (he : e 0 ∈ J) (hz : place e ∉ Z) (t : ℝ) : jt (plus G X t) e = jt G e + t • jt X e := by
  obtain ⟨a, d, s, b, l, u, p, x⟩ := sm_all hS oJ hG he hz; obtain ⟨a', d', s', b', l', u', p', x'⟩ := sm_all hS oJ hX he hz
  have L : ∀ {F F' : Event → ℝ} (c : Fin 4), ContDiffAt ℝ ∞ F e → ContDiffAt ℝ ∞ F' e → D c (fun z => F z + t * F' z) e = D c F e + t * D c F' e := fun c h h' => ((HasD.of h).add ((HasD.of h').cmul t)).v
  have xi : ∀ j i, ContDiffAt ℝ ∞ (fun z => G.x j z i) e := fun j i => (at3 i).contDiff.contDiffAt.comp e (x j)
  have xi' : ∀ j i, ContDiffAt ℝ ∞ (fun z => X.x j z i) e := fun j i => (at3 i).contDiff.contDiffAt.comp e (x' j)
  refine Prod.ext rfl (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
  · funext i; exact L _ a a'
  · funext i; exact L _ d d'
  · funext i; exact L _ u u'
  · funext i j; exact L _ (s i j) (s' i j)
  · funext m i j; exact L _ (s i j) (s' i j)
  · funext i j; exact L _ (b j) (b' j)
  · funext j; ext i; exact L _ (xi j i) (xi' j i)
lemma swell_plus (he : e 0 ∈ J) (hz : place e ∉ Z) (t : ℝ) : swell S (plus G X t) e = swell S G e + t * swell S X e := by
  obtain ⟨a, d, s, b, l, u, p, x⟩ := sm_all hS oJ hG he hz; obtain ⟨a', d', s', b', l', u', p', x'⟩ := sm_all hS oJ hX he hz
  have L : ∀ {F F' : Event → ℝ} (c : Fin 4), ContDiffAt ℝ ∞ F e → ContDiffAt ℝ ∞ F' e → D c (fun z => F z + t * F' z) e = D c F e + t * D c F' e := fun c h h' => ((HasD.of h).add ((HasD.of h').cmul t)).v
  have B : spread (plus G X t).b e = spread G.b e + t * spread X.b e := by unfold LCC9.spread; rw [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => L _ (b i) (b' i)
  have B' : spread (plus G X t).l e = spread G.l e + t * spread X.l e := by unfold LCC9.spread; rw [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => L _ (l i) (l' i)
  have E : D 0 (plus G X t).d e = D 0 G.d e + t * D 0 X.d e := L _ d d'
  have I : ⟪(plus G X t).b e, gradient S.f (place e)⟫ = ⟪G.b e, gradient S.f (place e)⟫ + t * ⟪X.b e, gradient S.f (place e)⟫ := by change ⟪G.b e + t • X.b e, _⟫ = _; rw [inner_add_left, real_inner_smul_left]
  unfold swell; simp only [B, B', E, I]; ring
lemma act_plus (he : e 0 ∈ J) (hz : place e ∉ Z) (t : ℝ) : act c K S (plus G X t) e = act c K S G e + t * two c K S G X e + t ^ 2 * act c K S X e := by
  have h := hG.plus hS.thin oJ hX t
  unfold act two
  rw [read hS oJ hG he hz, read hS oJ hX he hz, read hS oJ h he hz, jt_plus hS oJ hG hX he hz, swell_plus hS oJ hG hX he hz, (quad_at hS oJ hG he hz).line]
  ring
end

/-! ### one bounded piece -/
section
variable {D' : Set Event} (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (cD : IsCompact D') (hD : D' ⊆ {e | e 0 ∈ J})
include hS cD
lemma piece : MeasurableSet {e ∈ D' | place e ∉ Z} ∧ volume {e ∈ D' | place e ∉ Z} < ⊤ :=
  ⟨cD.measurableSet.inter ((hS.closed.preimage place_cd.continuous).measurableSet.compl), (measure_mono (sep_subset _ _)).trans_lt cD.measure_lt_top⟩
include oJ hG hD
theorem act_int : IntegrableOn (act (w.par S.mu) K S G) {e ∈ D' | place e ∉ Z} := by
  obtain ⟨mA, vA⟩ := piece hS cD
  obtain ⟨a, b, h⟩ := two_core hS oJ hG cD hD
  obtain ⟨M, δ, M0, d0, he⟩ := h.even_le
  set F : ℕ → Event → ℝ := fun m e => ((core w K S G (1 / ((m : ℝ) + 1)) e - core w K S G 0 e) + (core w K S G (-(1 / ((m : ℝ) + 1))) e - core w K S G 0 e)) / (2 * (1 / ((m : ℝ) + 1)) ^ 2)
  have lim : ∀ e ∈ {e ∈ D' | place e ∉ Z}, Tendsto (fun m : ℕ => F m e) atTop (𝓝 (act (w.par S.mu) K S G e)) := fun e he => by
    have q := h.even he; rw [h.at0 he] at q
    have s : Tendsto (fun m : ℕ => 1 / ((m : ℝ) + 1)) atTop (𝓝[≠] 0) := tendsto_nhdsWithin_iff.2 ⟨tendsto_one_div_add_atTop_nhds_zero_nat, .of_forall fun m => (by positivity : (0 : ℝ) < 1 / ((m : ℝ) + 1)).ne'⟩
    exact q.comp s
  have ms : AEMeasurable (act (w.par S.mu) K S G) (volume.restrict {e ∈ D' | place e ∉ Z}) := by
    refine aemeasurable_of_tendsto_metrizable_ae atTop (f := F) (fun m => ?_) ((ae_restrict_mem mA).mono lim)
    exact (((core_meas hS oJ hG cD hD _).sub (core_meas hS oJ hG cD hD _)).add ((core_meas hS oJ hG cD hD _).sub (core_meas hS oJ hG cD hD _))).div_const _
  refine IntegrableOn.of_bound vA ms.aestronglyMeasurable M ((ae_restrict_mem mA).mono fun e hA => ?_)
  refine le_of_tendsto (h.even hA).norm (?_ : ∀ᶠ r in 𝓝[≠] (0 : ℝ), _)
  filter_upwards [mem_nhdsWithin_of_mem_nhds (Metric.closedBall_mem_nhds (0 : ℝ) d0)] with r hr
  rw [mem_closedBall_zero_iff, Real.norm_eq_abs] at hr
  exact he e hA r hr
end

/-- THE EQUATION: against every change X the two-sided form sums to nothing -/
theorem first (hL : w.Lam = 0) (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (ha : Allowed w K S Z J G) (hX : Bump Z J X) : Integrable (two (w.par S.mu) K S G X) ∧ ∫ e, two (w.par S.mu) K S G X e = 0 := by
  obtain ⟨fX, C, cC, hC, z⟩ := id hX
  obtain ⟨v, hv, dv⟩ := ha X hX
  obtain ⟨mA, vA⟩ := piece hS cC
  set A := {e ∈ C | place e ∉ Z} with hA
  have null : ∀ᵐ e : Event, place e ∉ Z := by have := place_null (Z := Z) hS.thin; rw [ae_iff]; simpa using this
  have iG := act_int hS oJ hG cC hC; have iX := act_int hS oJ fX cC hC
  have i1 := act_int hS oJ (hG.plus hS.thin oJ fX 1) cC hC
  have iT : IntegrableOn (two (w.par S.mu) K S G X) A := by
    refine IntegrableOn.congr_fun ((i1.sub iG).sub iX) (fun e he => ?_) mA
    have := act_plus hS oJ hG fX (hC he.1) he.2 1
    change act (w.par S.mu) K S (plus G X 1) e - act (w.par S.mu) K S G e - act (w.par S.mu) K S X e = _
    rw [this]; ring
  have sm : ∀ t, Same C G (plus G X t) := fun t e he => by
    obtain ⟨a, d, s, b, l, u, p, x⟩ := z e he
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, fun j => ?_⟩ <;> simp only [plus, a, d, s, b, l, u, p, x, mul_zero, smul_zero, add_zero]
  have val : ∀ t, v t = t * (∫ e in A, two (w.par S.mu) K S G X e) + t ^ 2 * ∫ e in A, act (w.par S.mu) K S X e := fun t => by
    have a := s1 k w K S Z J G (plus G X t) C hL hS oJ hG (hG.plus hS.thin oJ fX t) cC hC (sm t)
    rw [tendsto_nhds_unique (hv t) a]
    have b : ∫ e, ((moving (w.par S.mu) K S (plus G X t) e - holding (w.par S.mu) K S (plus G X t) e) - (moving (w.par S.mu) K S G e - holding (w.par S.mu) K S G e)) = ∫ e in A, (t * two (w.par S.mu) K S G X e + t ^ 2 * act (w.par S.mu) K S X e) := by
      rw [← setIntegral_eq_integral_of_ae_compl_eq_zero (s := A) (null.mono fun e hz he => by
        have : e ∉ C := fun h => he ⟨h, hz⟩
        rw [mv_off (sm t) cC this, sub_self])]
      refine setIntegral_congr_fun mA fun e he => ?_
      have := act_plus hS oJ hG fX (hC he.1) he.2 t
      change act (w.par S.mu) K S (plus G X t) e - act (w.par S.mu) K S G e = _
      rw [this]; ring
    rw [b, integral_add (iT.const_mul t) (iX.const_mul _), integral_const_mul, integral_const_mul]
  have z1 : ∫ e in A, two (w.par S.mu) K S G X e = 0 := by
    have : v = fun t => t * (∫ e in A, two (w.par S.mu) K S G X e) + t ^ 2 * ∫ e in A, act (w.par S.mu) K S X e := funext val
    rw [this] at dv
    have d := ((hasDerivAt_id (0 : ℝ)).mul_const (∫ e in A, two (w.par S.mu) K S G X e)).add (((hasDerivAt_id (0 : ℝ)).pow 2).mul_const (∫ e in A, act (w.par S.mu) K S X e))
    have := dv.unique (f := fun t => t * (∫ e in A, two (w.par S.mu) K S G X e) + t ^ 2 * ∫ e in A, act (w.par S.mu) K S X e) d; simpa using this.symm
  have off : ∀ e ∉ C, two (w.par S.mu) K S G X e = 0 := fun e he => by
    have o : ∀ᶠ z in 𝓝 e, z ∉ C := cC.isClosed.isOpen_compl.mem_nhds he
    have D0 : ∀ {F : Event → ℝ}, (∀ e ∉ C, F e = 0) → ∀ c, D c F e = 0 := fun h c => by rw [D_near (F := fun _ => 0) (o.mono h) c]; exact (HasD.const 0).v
    obtain ⟨a, d, s, b, l, u, p, x⟩ := z e he
    have j0 : jt X e = 0 := by
      refine Prod.ext (Prod.ext a (Prod.ext d (Prod.ext s (Prod.ext b (Prod.ext p (funext x)))))) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
      · funext i; exact D0 (fun e he => (z e he).1) _
      · funext i; exact D0 (fun e he => (z e he).2.1) _
      · funext i; exact D0 (fun e he => (z e he).2.2.2.2.2.1) _
      · funext i j; exact D0 (F := fun z => X.s z i j) (fun e he => by rw [(z e he).2.2.1]; rfl) _
      · funext m i j; exact D0 (F := fun z => X.s z i j) (fun e he => by rw [(z e he).2.2.1]; rfl) _
      · funext i j; exact D0 (F := fun z => X.b z j) (fun e he => by rw [(z e he).2.2.2.1]; rfl) _
      · funext j; ext i; exact D0 (F := fun z => X.x j z i) (fun e he => by rw [(z e he).2.2.2.2.2.2.2 j]; rfl) _
    have sw : swell S X e = 0 := by
      unfold swell LCC9.spread
      rw [D0 (fun e he => (z e he).2.1), b, Finset.sum_eq_zero fun i _ => D0 (F := fun z => X.b z i) (fun e he => by rw [(z e he).2.2.2.1]; rfl) i.succ, Finset.sum_eq_zero fun i _ => D0 (F := fun z => X.l z i) (fun e he => by rw [(z e he).2.2.2.2.1]; rfl) i.succ]; simp
    unfold two; rw [j0, sw]; unfold pol; rw [add_zero]
    have q0 : QQ (w.par S.mu) K S (place e) (0 : Jt k) = 0 := by
      unfold QQ q1 q2 q3 q4 q5 q6 q7 q8 q9 q10 q11
      have z1 : ∀ (F : Space → ℝ) y, twice F y 0 = 0 := fun F y => by unfold twice; simp
      simp [jtw, jga, dv, sa, pz, py, bt, dbt, Ja, Jd, Js, Jb, Jp, Jx, Jda, Jdd, Jdu, Jst, Jds, Jdb, Jv, z1, LCC10.one]
    rw [q0]; ring
  have ind : A.indicator (two (w.par S.mu) K S G X) =ᵐ[volume] two (w.par S.mu) K S G X := null.mono fun e hz => by
    by_cases he : e ∈ C
    · exact indicator_of_mem (show e ∈ A from ⟨he, hz⟩) _
    · rw [indicator_of_notMem fun h : e ∈ A => he h.1, off e he]
  exact ⟨((integrable_indicator_iff mA).2 iT).congr ind, by rw [← integral_congr_ae ind, integral_indicator mA, z1]⟩
end LCC14
