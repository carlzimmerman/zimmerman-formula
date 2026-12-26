import LCC14_FadeQ
/-! A ripple times a smooth function; and the helper's law: the slices grow at the pace the helper takes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G Φ : Rip k} {e : Event} {t : ℝ} {m : ℕ} {Θ : Event → ℝ}

section
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : Event → E}
lemma Jump.mulr (h : Jump Z J F) (cΘ : ContDiff ℝ ∞ Θ) : Jump Z J fun e => Θ e • F e :=
  ⟨fun e he hz => cΘ.contDiffAt.smul (h.1 e he hz), fun C hC cC => by
    obtain ⟨B, b⟩ := h.2 C hC cC; obtain ⟨M, hM⟩ := cC.exists_bound_of_continuousOn cΘ.continuous.continuousOn
    exact ⟨M * B, fun e he => by rw [norm_smul]; exact mul_le_mul (hM e he) (b e he) (norm_nonneg _) ((norm_nonneg _).trans (hM e he))⟩⟩
lemma Lat.smulr {x : Event} (h : Lat F x) (cΘ : ContDiff ℝ ∞ Θ) : Lat (fun e => Θ e • F e) x :=
  ((Lat.of (cΘ.contDiffAt.of_le (by simp))).pair h).post (φ := fun p : ℝ × E => p.1 • p.2) (by fun_prop)
lemma Kink.mulr (h : Kink Z J F) (oJ : IsOpen J) (cΘ : ContDiff ℝ ∞ Θ) : Kink Z J fun e => Θ e • F e :=
  .of oJ (fun e he hz => cΘ.contDiffAt.smul (h.1 e he hz)) fun e he => (h.lat oJ he).smulr cΘ
lemma Soft.mulr (h : Soft Z J F) (oJ : IsOpen J) (cΘ : ContDiff ℝ ∞ Θ) : Soft Z J fun e => Θ e • F e := by
  refine .of oJ (fun e he hz => cΘ.contDiffAt.smul (h.1 e he hz)) (fun e he => (cΘ.differentiable (by simp) e).smul (h.2.1 e he)) fun e he => ?_
  have cd : ContDiff ℝ ∞ (fderiv ℝ Θ) := cΘ.fderiv_right (by simp)
  have a := (h.slat oJ he).smulr cΘ
  have b := ((Lat.of (x := e) (cd.contDiffAt.of_le (by simp : (1 : WithTop ℕ∞) ≤ ∞))).pair (h.lat oJ he)).post (φ := fun p : (Event →L[ℝ] ℝ) × E => p.1.smulRight p.2) (by fun_prop)
  refine (a.add b).congr ?_
  filter_upwards [(isOpen_time oJ).mem_nhds he] with y hy
  exact ((cΘ.differentiable (by simp) y).hasFDerivAt.smul (h.2.1 y hy).hasFDerivAt).fderiv
end

noncomputable def mulr (Θ : Event → ℝ) (Φ : Rip k) : Rip k where
  a e := Θ e • Φ.a e
  d e := Θ e • Φ.d e
  s e := Θ e • Φ.s e
  b e := Θ e • Φ.b e
  l e := Θ e • Φ.l e
  u e := Θ e • Φ.u e
  p e := Θ e • Φ.p e
  x j e := Θ e • Φ.x j e
theorem Fair.mulr (hZ : volume Z = 0) (oJ : IsOpen J) (h : Fair Z J Φ) (cΘ : ContDiff ℝ ∞ Θ) : Fair Z J (mulr Θ Φ) where
  a := h.a.mulr oJ cΘ
  d := h.d.mulr oJ cΘ
  s := h.s.mulr oJ cΘ
  b := h.b.mulr oJ cΘ
  l := h.l.mulr oJ cΘ
  u := h.u.mulr oJ cΘ
  p := h.p.mulr cΘ
  x j := (h.x j).mulr cΘ
  v j := Jump.toLp fun i => by
    have a := (h.x j).i i
    refine Jump.slope0 hZ oJ (fun e he hz => cΘ.contDiffAt.mul (a.1 e he hz)) fun C hC cC => ?_
    obtain ⟨B, b⟩ := a.2 C hC cC; obtain ⟨B', b'⟩ := ((h.v j).i i).2 C hC cC
    obtain ⟨M, hM⟩ := cC.exists_bound_of_continuousOn cΘ.continuous.continuousOn
    obtain ⟨M', hM'⟩ := cC.exists_bound_of_continuousOn (((cΘ.continuous_fderiv (by simp)).clm_apply continuous_const : Continuous fun e => fderiv ℝ Θ e (Pi.single 0 1))).continuousOn
    refine ⟨M * B' + B * M', fun e he hz => ?_⟩
    have q := (hmul (HasD.of (c := 0) (cΘ.contDiffAt (x := e))) (HasD.of (a.1 e (hC he) hz))).v
    change |D 0 (fun z => Θ z * Φ.x j z i) e| ≤ _
    rw [q]
    refine (abs_add_le _ _).trans (add_le_add ?_ ?_) <;> rw [abs_mul]
    · exact mul_le_mul (hM e he) (b' e he) (abs_nonneg _) ((norm_nonneg _).trans (hM e he))
    · rw [mul_comm B]; exact mul_le_mul (hM' e he) (b e he) (abs_nonneg _) ((norm_nonneg _).trans (hM' e he))
  sym e he i j := by change Θ e * Φ.s e i j = Θ e * Φ.s e j i; rw [h.sym e he]
  even e he := by change ∑ i, Θ e * Φ.s e i i = 0; rw [← Finset.mul_sum, h.even e he, mul_zero]

/-- what is read of it, besides the function times what is read: the function's slope in time, and in space -/
noncomputable def sl0 (Φ : Rip k) (e : Event) : Jt k := ((0, 0, 0, 0, 0, 0), (0, 0, 0), (Φ.s e, 0, 0), fun j => Φ.x j e)
noncomputable def sli (i : Fin 3) (Φ : Rip k) (e : Event) : Jt k := ((0, 0, 0, 0, 0, 0), (Pi.single i (Φ.a e), Pi.single i (Φ.d e), Pi.single i (Φ.u e)), (0, Pi.single i (Φ.s e), fun m l => if m = i then Φ.b e l else 0), 0)
section
variable (hS : Home c K S Z) (oJ : IsOpen J) (h : Fair Z J Φ) (cΘ : ContDiff ℝ ∞ Θ) (he : e 0 ∈ J) (hz : place e ∉ Z)
include hS oJ h cΘ he hz
lemma jt_mulr : jt (mulr Θ Φ) e = Θ e • jt Φ e + D 0 Θ e • sl0 Φ e + ∑ i : Fin 3, D i.succ Θ e • sli i Φ e := by
  obtain ⟨a, d, s, b, l, u, p, x⟩ := sm_all hS oJ h he hz
  have L : ∀ {F : Event → ℝ} (c : Fin 4), ContDiffAt ℝ ∞ F e → D c (fun z => Θ z * F z) e = Θ e * D c F e + D c Θ e * F e := fun c h => (hmul (HasD.of cΘ.contDiffAt) (HasD.of h)).v
  have xi : ∀ j i, ContDiffAt ℝ ∞ (fun z => Φ.x j z i) e := fun j i => (at3 i).contDiff.contDiffAt.comp e (x j)
  rw [Fin.sum_univ_three]
  refine Prod.ext ?_ (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
  · simp [jt, sl0, sli, mulr]; rfl
  · funext i; refine (L _ a).trans ?_; fin_cases i <;> simp [jt, sl0, sli] <;> ring
  · funext i; refine (L _ d).trans ?_; fin_cases i <;> simp [jt, sl0, sli] <;> ring
  · funext i; refine (L _ u).trans ?_; fin_cases i <;> simp [jt, sl0, sli] <;> ring
  · funext i j; refine (L _ (s i j)).trans ?_; simp [jt, sl0, sli]
  · funext m i j; refine (L _ (s i j)).trans ?_; fin_cases m <;> simp [jt, sl0, sli] <;> ring
  · funext i j; refine (L _ (b j)).trans ?_; fin_cases i <;> simp [jt, sl0, sli] <;> ring
  · funext j; ext i; refine (L _ (xi j i)).trans ?_; simp [jt, sl0, sli]
end

/-! ### the helper's law -/
lemma ebb_eq {F : Event → ℝ} (h : DifferentiableAt ℝ F e) : ebb F e = D 0 F e := by
  have k : HasDerivAt (fun t : ℝ => (Fin.cons t fun i : Fin 3 => e i.succ : Event)) (Pi.single 0 1) (e 0) := by
    have q : (fun t : ℝ => (Fin.cons t fun i : Fin 3 => e i.succ : Event)) = fun t => e + (t - e 0) • Pi.single 0 1 := by
      funext t c; refine Fin.cases ?_ (fun i => ?_) c <;> simp
    rw [q]; simpa using ((((hasDerivAt_id (e 0)).sub_const (e 0)).smul_const (Pi.single 0 1 : Event)).const_add e)
  have q : (Fin.cons (e 0) fun i : Fin 3 => e i.succ : Event) = e := Fin.cons_self_tail e
  unfold ebb; exact (HasFDerivAt.comp_hasDerivAt (l := F) (e 0) (by rw [q]; exact h.hasFDerivAt) k).deriv
lemma D_jump {F : Event → ℝ} (h : Kink Z J F) (oJ : IsOpen J) (c : Fin 4) : Jump Z J (D c F) :=
  ⟨fun e he hz => LCC10.D_cd' (h.1 e he hz) c (by simp), fun C hC cC => by obtain ⟨B, _, b⟩ := h.Dbd oJ cC hC; exact ⟨B, fun e he => (b e he).2 c⟩⟩
lemma one_tend : Tendsto (fun x : Space => 1 / (1 + ‖x‖)) (cocompact Space) (𝓝 0) := by
  have a : Tendsto (fun x : Space => 1 + ‖x‖) (cocompact Space) atTop := tendsto_atTop_add_const_left _ _ (tendsto_norm_cocompact_atTop)
  have b := a.inv_tendsto_atTop
  exact b.congr fun x => by simp

section
variable (hL : w.Lam = 0) (E : Env (w.par S.mu) K S Z) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Around w K S Z J G)
include hL E oJ oc A
/-- against every function of place with a slope it sums to nothing -/
lemma swell_weak {φ : Space → ℝ} (cφ : ContDiff ℝ ∞ φ) (sφ : HasCompactSupport φ) (i : Fin 3) (ht : t ∈ J) : ∫ x : Space, swell S G (pt t x) * sl φ x i = 0 := by
  have hS := E.home; have hG := A.fair
  obtain ⟨R, hR⟩ := sφ.isCompact.isBounded.subset_ball (0 : Space)
  have bs : ∀ x, sl φ x i = bx R x * sl φ x i := fun x => by
    unfold bx; split_ifs with q
    · rw [one_mul]
    · have : x ∉ tsupport φ := fun k => q (by simpa using hR k)
      have z : fderiv ℝ φ x = 0 := image_eq_zero_of_notMem_tsupport fun k => this (tsupport_fderiv_subset ℝ k)
      unfold sl; rw [z]; simp
  have dφ : De Z J 4 fun e => sl φ (place e) i := by
    have c1 : Continuous fun x => sl φ x i := (cφ.continuous_fderiv (by simp)).clm_apply continuous_const
    obtain ⟨B, b⟩ := (sφ.fderiv ℝ).exists_bound_of_continuous (cφ.continuous_fderiv (by simp))
    refine De.lump (F := fun x => sl φ x i) (c1.measurable.comp measurable_subtype_coe) (R := R) (B := B) (fun x hx => by rw [bs]; unfold bx; rw [ite_eq_right (not_lt.2 hx), zero_mul]) (fun x _ _ => ?_) 4
    have := (fderiv ℝ φ x).le_opNorm (EuclideanSpace.single i 1)
    simp only [PiLp.norm_single, norm_one, mul_one] at this; exact this.trans (b x)
  have F4 : De Z J 4 fun e => swell S G e * sl φ (place e) i := by
    have fi := E.dfi (J := J); have ni := E.dni (J := J)
    have a1 := (((D_jump hG.d oJ 0).cut R 0).mul fi).cmul 6
    have a2 := De.sum (Z := Z) (J := J) (m := 0) Finset.univ fun i : Fin 3 => (D_jump ((hG.b.i oJ i).kink oJ) oJ i.succ).cut R 0
    have a3 := ((De.sum (Z := Z) (J := J) (m := 0) Finset.univ fun i : Fin 3 => ((((hG.b.i oJ i).kink oJ).jump oJ).cut R 0).mul ((E.dsf i).mono (m' := 0) (by norm_num))).mul fi).cmul 6
    have a4 := ((De.sum (Z := Z) (J := J) (m := 0) Finset.univ fun i : Fin 3 => (D_jump ((hG.l.i oJ i).kink oJ) oJ i.succ).cut R 0).mul (fi.pow 6)).cmul 3
    refine (((E.df.mul ni).mul (((a1.sub a2).sub a3).sub a4)).mul dφ).mono (m' := 4) (by norm_num) |>.congr fun e _ _ => ?_
    conv_lhs => rw [bs]
    unfold swell LCC9.spread; rw [dot_grad]; simp only [mul_assoc, ← Finset.mul_sum]; unfold sl; simp only [div_eq_mul_inv, inv_pow]; ring
  refine still0 oJ (g := fun t => ∫ x : Space, swell S G (pt t x) * sl φ x i) ?_ (fun T cT kT sT => ?_) t ht
  · have := F4.cont hS.closed oJ hS.thin le_rfl; simpa only [place_pt] using this
  -- the change: the helper alone
  set lam : Event → Space := fun e => (T (e 0) * φ (place e)) • EuclideanSpace.single i 1 with hlam
  have cl : ContDiff ℝ ∞ lam := ((cT.comp (by fun_prop : ContDiff ℝ ∞ fun e : Event => e 0)).mul (cφ.comp place_cd)).smul contDiff_const
  set X : Rip k := ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, lam, fun _ => 0, fun _ => 0, fun _ _ => 0⟩ with hX
  have sm : ∀ {F : Type} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : Event → F}, ContDiff ℝ ∞ f → Soft Z J f := fun h => .of oJ (fun e _ _ => h.contDiffAt) (fun e _ => h.differentiable (by simp) e) fun e _ => .of ((h.fderiv_right (m := 1) (by simp)).contDiffAt)
  have z0 : ∀ (F : Type) [NormedAddCommGroup F] [NormedSpace ℝ F], ContDiff ℝ ∞ fun _ : Event => (0 : F) := fun F _ _ => contDiff_const
  have fX : Fair Z J X := by
    refine ⟨(sm (z0 ℝ)).kink oJ, (sm (z0 ℝ)).kink oJ, sm (z0 Shape), sm (z0 Space), sm cl, (sm (z0 ℝ)).kink oJ, ((sm (z0 Space)).kink oJ).jump oJ, fun j => ((sm (z0 Space)).kink oJ).jump oJ, fun j => ?_, fun _ _ _ _ => rfl, fun _ _ => by simp [hX]⟩
    have : (fun e : Event => (WithLp.toLp 2 fun i => D 0 (fun z => X.x j z i) e : Space)) = fun _ => 0 := by funext e; ext i; exact (HasD.const (c := 0) (e := e) 0).v
    rw [this]; exact ((sm (z0 Space)).kink oJ).jump oJ
  have bX : Bump Z J X := by
    refine ⟨fX, (fun q : ℝ × Space => pt q.1 q.2) '' (tsupport T ×ˢ tsupport φ), (kT.isCompact.prod sφ.isCompact).image pt_cd.continuous, by rintro _ ⟨⟨s, x⟩, ⟨hs, _⟩, rfl⟩; exact (sT hs : s ∈ J), fun e he => ⟨rfl, rfl, rfl, rfl, ?_, rfl, rfl, fun _ => rfl⟩⟩
    change (T (e 0) * φ (place e)) • _ = _
    by_cases h1 : e 0 ∈ tsupport T
    · rw [image_eq_zero_of_notMem_tsupport (f := φ) (x := place e) fun h2 => he ⟨(e 0, place e), ⟨h1, h2⟩, pt_place e⟩]; simp
    · rw [image_eq_zero_of_notMem_tsupport h1]; simp
  obtain ⟨_, z⟩ := first hL hS oJ hG A.allowed bX
  have tw : ∀ᵐ e : Event, two (w.par S.mu) K S G X e = 4 / kpi (w.par S.mu) * (T (e 0) * (swell S G e * sl φ (place e) i)) := by
    have := place_null (Z := Z) hS.thin
    filter_upwards [(show ∀ᵐ e : Event, place e ∉ Z by rw [ae_iff]; simpa using this)] with e hz
    by_cases he : e 0 ∈ J
    · have d0 : ∀ c : Fin 4, D c (fun _ => (0 : ℝ)) e = 0 := fun c => (HasD.const 0).v
      have j0 : jt X e = 0 := by
        refine Prod.ext rfl (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
        · funext i; exact d0 _
        · funext i; exact d0 _
        · funext i; exact d0 _
        · funext i j; exact d0 _
        · funext m i j; exact d0 _
        · funext i j; exact d0 _
        · funext j; ext i; exact d0 _
      have sp : spread X.l e = T (e 0) * sl φ (place e) i := by
        have q : ∀ l : Fin 3, D l.succ (fun z => lam z l) e = if l = i then T (e 0) * sl φ (place e) i else 0 := fun l => by
          have q0 : (fun z => lam z l) = fun z => (if l = i then 1 else 0) * (T (z 0) * φ (place z)) := by funext z; simp [hlam]
          have q1 : HasD l.succ (fun z => T (z 0) * φ (place z)) (T (e 0) * sl φ (place e) l) e := by
            have := HasD.tm (c := l.succ) (cT.differentiable (by simp) (e 0)).hasDerivAt (HasD.of (c := l.succ) (cφ.comp place_cd).contDiffAt (e := e))
            simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add] at this
            have q2 : D l.succ (φ ∘ place) e = sl φ (place e) l := D_place (cφ.differentiable (by simp) _) l
            rwa [q2] at this
          rw [q0, (q1.cmul _).v]; split_ifs with hl
          · rw [hl, one_mul]
          · rw [zero_mul]
        unfold LCC9.spread; change ∑ l : Fin 3, D l.succ (fun z => lam z l) e = _
        rw [Finset.sum_congr rfl fun l _ => q l]; simp
      have sb : spread X.b e = 0 := Finset.sum_eq_zero fun i _ => d0 _
      have sw : swell S X e = S.f (place e) / S.n (place e) * (-3 * (T (e 0) * sl φ (place e) i) / S.f (place e) ^ 6) := by
        unfold swell; rw [sp, sb]; change _ * (6 * D 0 (fun _ => 0) e / _ - 0 - 6 * ⟪(0 : Space), _⟫ / _ - _) = _; rw [d0, inner_zero_left]; ring
      unfold two; rw [j0, (quad_at hS oJ hG he hz).pol_zero, sw]
      have := E.n0 (place e); have := E.f0 (place e); have := kpi_pos (w.par S.mu); field_simp; ring
    · have : T (e 0) = 0 := image_eq_zero_of_notMem_tsupport fun k => he (sT k)
      rw [this]
      -- X is zero near e
      have o : ∀ᶠ z in 𝓝 e, lam z = 0 := by
        have c0 : ContinuousAt (fun z : Event => z 0) e := (continuous_apply 0).continuousAt
        have : ∀ᶠ z : Event in 𝓝 e, z 0 ∉ tsupport T := c0.eventually ((isClosed_tsupport T).isOpen_compl.mem_nhds fun k => he (sT k))
        filter_upwards [this] with z hz; simp only [hlam]; rw [image_eq_zero_of_notMem_tsupport hz]; simp
      have d0 : ∀ c : Fin 4, D c (fun _ => (0 : ℝ)) e = 0 := fun c => (HasD.const 0).v
      have j0 : jt X e = 0 := by
        refine Prod.ext rfl (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
        · funext i; exact d0 _
        · funext i; exact d0 _
        · funext i; exact d0 _
        · funext i j; exact d0 _
        · funext m i j; exact d0 _
        · funext i j; exact d0 _
        · funext j; ext i; exact d0 _
      have sb : spread X.b e = 0 := Finset.sum_eq_zero fun i _ => d0 _
      have sp : spread X.l e = 0 := Finset.sum_eq_zero fun i _ => by rw [D_near (F := fun _ => 0) (o.mono fun z hz => by change lam z i = 0; rw [hz]; rfl) i.succ]; exact d0 _
      have sw : swell S X e = 0 := by
        unfold swell; rw [sp, sb]; change _ * (6 * D 0 (fun _ => 0) e / _ - 0 - 6 * ⟪(0 : Space), _⟫ / _ - _) = _; rw [d0, inner_zero_left]; ring
      unfold two; rw [j0, sw]; unfold pol; rw [add_zero]
      have t := two_diff hS hz
      rw [(QQ_quad (w.par S.mu) K S t.1 t.2).at0]; ring
  rw [integral_congr_ae tw, integral_const_mul] at z
  have fb := (F4.fub hS.closed oJ hS.thin le_rfl cT.continuous kT sT oc).2
  rw [fb] at z
  have := (mul_eq_zero.1 z).resolve_left (by have := kpi_pos (w.par S.mu); positivity)
  simpa only [place_pt] using this
/-- THE HELPER'S LAW: the slices grow at the pace the helper takes, no more -/
theorem swell_zero (he : e 0 ∈ J) (hz : place e ∉ Z) : swell S G e = 0 := by
  have hS := E.home; have hG := A.fair
  set t := e 0 with ht
  set g : Space → ℝ := fun x => S.f x / S.n x * (6 * (rate G).d (pt t x) / S.f x - spread G.b (pt t x) - 6 * ⟪G.b (pt t x), gradient S.f x⟫ / S.f x - 3 * spread G.l (pt t x) / S.f x ^ 6) with hg
  have cp : Continuous fun x : Space => pt t x := pt_cd.continuous.comp (by fun_prop : Continuous fun x : Space => (t, x))
  have at' : ∀ {F : Type} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : Event → F}, Kink Z J f → Continuous fun x : Space => f (pt t x) := fun {F} _ _ {f} h => continuous_iff_continuousAt.2 fun x => ContinuousAt.comp (f := fun x => pt t x) (h.lat oJ (show pt t x 0 ∈ J from he)).cont cp.continuousAt
  have cgf : Continuous fun x => gradient S.f x := continuous_iff_continuousAt.2 fun x => (InnerProductSpace.toDual ℝ Space).symm.continuous.continuousAt.comp (hS.f.at_rest x).1.2.cont
  have cs : ∀ {V : Event → Space}, Soft Z J V → Continuous fun x : Space => spread V (pt t x) := fun h => continuous_finsetSum _ fun i _ => at' ((h.i oJ i).D oJ i.succ)
  have cg : Continuous g := by
    refine (E.cf.div E.cn fun x => (E.n0 x).ne').mul ((((continuous_const.mul (at' A.fair'.d)).div E.cf fun x => (E.f0 x).ne').sub (cs hG.b)).sub ((continuous_const.mul ((at' (hG.b.kink oJ)).inner cgf)).div E.cf fun x => (E.f0 x).ne') |>.sub ((continuous_const.mul (cs hG.l)).div (E.cf.pow 6) fun x => by have := E.f0 x; positivity))
  have eg : ∀ x ∉ Z, g x = swell S G (pt t x) := fun x hx => by
    have : (rate G).d (pt t x) = D 0 G.d (pt t x) := ebb_eq ((hG.d.1 (pt t x) he (by rwa [place_pt])).differentiableAt (by simp))
    simp only [hg, this]; unfold swell; simp only [place_pt]
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using hS.thin
  have st := steady cg fun φ cφ sφ v => by
    have dc : ∀ x, fderiv ℝ φ x v = ∑ i, v i * sl φ x i := fun x => by
      conv_lhs => rw [show v = ∑ i, v i • EuclideanSpace.single i (1 : ℝ) by ext j; simp [Finset.sum_apply, Pi.single_apply]]
      rw [map_sum]; exact Finset.sum_congr rfl fun i _ => by rw [map_smul, smul_eq_mul]; rfl
    have ii : ∀ i, Integrable fun x => g x * sl φ x i := fun i => (cg.mul ((cφ.continuous_fderiv (by simp)).clm_apply continuous_const)).integrable_of_hasCompactSupport ((sφ.fderiv_apply (𝕜 := ℝ) _).mul_left)
    have : (fun x => g x * fderiv ℝ φ x v) = fun x => ∑ i, v i * (g x * sl φ x i) := by funext x; rw [dc, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [this, integral_finsetSum _ fun i _ => (ii i).const_mul _]
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [integral_const_mul, integral_congr_ae (nz.mono fun x hx => by simp only [eg x hx] : (fun x => g x * sl φ x i) =ᵐ[volume] fun x => swell S G (pt t x) * sl φ x i), swell_weak hL E oJ oc A cφ sφ i he, mul_zero]
  -- far away it is nothing
  have lim : Tendsto g (cocompact Space) (𝓝 0) := by
    obtain ⟨Bd, bd⟩ := A.far'.d t t (by simpa using he)
    choose Bb bb using fun i => A.far.b i t t (by simpa using he)
    obtain ⟨Bf, bf⟩ := E.far
    have tI : ∀ x, pt t x 0 ∈ Icc t t := fun x => by simp [pt_time]
    have h1 : Tendsto (fun x : Space => (rate G).d (pt t x)) (cocompact Space) (𝓝 0) := by
      refine squeeze_zero_norm (a := fun x => Bd * (1 / (1 + ‖x‖))) (fun x => ?_) (by simpa using one_tend.const_mul Bd)
      have := (bd (pt t x) (tI x)).1; rw [place_pt] at this; rw [Real.norm_eq_abs, mul_one_div]; exact this
    have sq : ∀ {B : ℝ} (x : Space), B / (1 + ‖x‖) ^ 2 ≤ |B| * (1 / (1 + ‖x‖)) := fun {B} x => by
      have p := one_far x
      rw [mul_one_div]
      exact (div_le_div_of_nonneg_right (le_abs_self B) (by positivity)).trans (div_le_div_of_nonneg_left (abs_nonneg _) p (by nlinarith [norm_nonneg x]))
    have h2 : Tendsto (fun x : Space => spread G.b (pt t x)) (cocompact Space) (𝓝 0) := by
      have : ∀ i : Fin 3, Tendsto (fun x : Space => D i.succ (fun z => G.b z i) (pt t x)) (cocompact Space) (𝓝 0) := fun i => by
        refine squeeze_zero_norm (a := fun x => |Bb i| * (1 / (1 + ‖x‖))) (fun x => ?_) (by simpa using one_tend.const_mul |Bb i|)
        have := (bb i (pt t x) (tI x)).2; rw [place_pt] at this
        exact ((vabs (grad (fun z => G.b z i) (pt t x)) i).trans this).trans (sq x)
      have q := tendsto_finsetSum Finset.univ fun i _ => this i
      rw [Finset.sum_const_zero] at q; exact q
    have h3 : Tendsto (fun x : Space => ⟪G.b (pt t x), gradient S.f x⟫) (cocompact Space) (𝓝 0) := by
      have q : ∀ x : Space, ⟪G.b (pt t x), gradient S.f x⟫ = ∑ i, G.b (pt t x) i * sl S.f x i := fun x => dot_grad
      simp only [q]
      have : ∀ i : Fin 3, Tendsto (fun x : Space => G.b (pt t x) i * sl S.f x i) (cocompact Space) (𝓝 0) := fun i => by
        refine squeeze_zero_norm (a := fun x => (|Bb i| * |Bf|) * (1 / (1 + ‖x‖))) (fun x => ?_) (by simpa using one_tend.const_mul (|Bb i| * |Bf|))
        have p := one_far x
        have a := (bb i (pt t x) (tI x)).1; rw [place_pt] at a
        have a' : |G.b (pt t x) i| ≤ |Bb i| := a.trans ((div_le_div_of_nonneg_right (le_abs_self _) p.le).trans (div_le_self (abs_nonneg _) (by linarith [norm_nonneg x])))
        have b' := ((sl_le S.f x i).trans (bf x).2.1).trans (sq x)
        rw [norm_mul, mul_assoc]; exact mul_le_mul a' b' (norm_nonneg _) (abs_nonneg _)
      simpa using tendsto_finsetSum Finset.univ fun i _ => this i
    have h4 : Tendsto (fun x : Space => spread G.l (pt t x)) (cocompact Space) (𝓝 0) := A.helper t he
    refine squeeze_zero_norm (a := fun x => 4 * (12 * |(rate G).d (pt t x)| + |spread G.b (pt t x)| + 12 * |⟪G.b (pt t x), gradient S.f x⟫| + 192 * |spread G.l (pt t x)|)) (fun x => ?_) (by simpa using ((((h1.abs.const_mul 12).add h2.abs).add (h3.abs.const_mul 12)).add (h4.abs.const_mul 192)).const_mul 4)
    have n1 := E.n1 x; have f1 := E.f1 x; have n0 := E.n0 x; have f0 := E.f0 x
    have r1 : S.f x / S.n x ≤ 4 := by rw [div_le_iff₀ n0]; linarith
    have r2 : (S.f x)⁻¹ ≤ 2 := inv_le_of_inv_le₀ two_pos (by linarith)
    have r3 : (S.f x ^ 6)⁻¹ ≤ 64 := by rw [← inv_pow]; calc _ ≤ (2 : ℝ) ^ 6 := pow_le_pow_left₀ (by positivity) r2 6
                                                          _ = 64 := by norm_num
    simp only [hg]; rw [Real.norm_eq_abs, abs_mul, abs_of_pos (div_pos f0 n0)]
    refine mul_le_mul r1 ?_ (abs_nonneg _) (by norm_num)
    have k1 : |6 * (rate G).d (pt t x) / S.f x| ≤ 12 * |(rate G).d (pt t x)| := by
      rw [div_eq_mul_inv, abs_mul, abs_mul, abs_of_pos (inv_pos.2 f0), abs_of_pos (by norm_num : (0 : ℝ) < 6)]; nlinarith [abs_nonneg ((rate G).d (pt t x))]
    have k3 : |6 * ⟪G.b (pt t x), gradient S.f x⟫ / S.f x| ≤ 12 * |⟪G.b (pt t x), gradient S.f x⟫| := by
      rw [div_eq_mul_inv, abs_mul, abs_mul, abs_of_pos (inv_pos.2 f0), abs_of_pos (by norm_num : (0 : ℝ) < 6)]; nlinarith [abs_nonneg ⟪G.b (pt t x), gradient S.f x⟫]
    have k4 : |3 * spread G.l (pt t x) / S.f x ^ 6| ≤ 192 * |spread G.l (pt t x)| := by
      rw [div_eq_mul_inv, abs_mul, abs_mul, abs_of_pos (by positivity : 0 < (S.f x ^ 6)⁻¹), abs_of_pos (by norm_num : (0 : ℝ) < 3)]; nlinarith [abs_nonneg (spread G.l (pt t x))]
    refine (abs_sub _ _).trans (add_le_add ((abs_sub _ _).trans (add_le_add ((abs_sub _ _).trans (add_le_add k1 le_rfl)) k3)) k4)
  have g0 : g (place e) = 0 := tendsto_nhds_unique (tendsto_const_nhds.congr fun x => st (place e) x) lim
  rw [← g0, eg _ hz, pt_place]
end
end LCC14
