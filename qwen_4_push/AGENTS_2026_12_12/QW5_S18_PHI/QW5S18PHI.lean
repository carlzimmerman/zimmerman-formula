import QW5S18PHI_Bridge

/-!
# QW5 S18_PHI (2/2): `Phi_cont`, `lip_bound` and the interchange on the enlarged PG chart

The port of A7's block (d) from the analytic class on the static chart to the smooth class on the enlarged
chart `D6 (pgRadii M Lam)`:

* `Jp_cont_pg` — joint continuity of every slot of the varied jet on the enlarged chart;
* `window_pg` — a uniform `ε`-window over the compact support in which `det G < 0` and `Q > 0` along the
  variation (the background values are `det G = -r^{-4} sin^{-2} θ < 0` and `Q = 1`);
* `carriers_cont_pg` — continuity in `(ε,x)` of the four carriers `Sg`, `aL`, `cL`, `pL`, `bL`, `rq`;
* `lip_bound_pg` — **the Lipschitz bound**: `∃ e > 0, ∃ C, ∀ x ∈ Kc, ∀ ε, |ε| < e →
  |Phi (ε,x)| ≤ C |ε|`, uniformly on the compact support;
* `Phi_cont_pg` — continuity of `x ↦ Phi (ε,x)` at each `ε` of the window;
* `Dfv_eq_pg`, `Phi_hasDeriv_pg`, `Dfv_cont_pg` — the pointwise derivative, the derivative at `ε = 0`, and
  continuity of the derivative;
* `action_hasDeriv_pg` — **the interchange**, A7's `action_hasDeriv`: `d/dε ∫ Phi = ∫ d/dε Phi` at `0`;
* `dSm_eq_integral_Phi` — the FEQ1-vocabulary form: `FEQ1.dSm = ∫ A7.Phi` (the bridge, integrated);
* `first_variation_value_bridge` — the two vocabularies' first-variation values are ONE number;
* `stealth_action_stationary_pg` — A7's main theorem on the enlarged chart, with the wave-4 derived
  gravitational first variation (`HilbertIntegratedPG`).

Nothing is extended beyond the scope `pgChart M Lam` (the black-hole branch; the bifurcation sphere is not
part of the chart, `QW4S18.bifurcation_excluded_from_pg_scope`).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
-/

noncomputable section
namespace QW5.S18Phi

open BHS1.A5 BHS1.A6 BHS1.A7
open QW4S18
open Filter Topology
open scoped ContDiff

variable {s M Lam : ℝ} {gam dF0 : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## 1. Joint continuity of the varied jet on the enlarged chart -/

/-- the varied jet is jointly continuous in `(ε,x)` at every point of the enlarged chart. -/
lemma Jp_cont_pg (hV : VarPG M Lam δ Kc) {p : ℝ × X} (hp : p.2 ∈ pgChart M Lam) :
    (∀ a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).G a b) p) ∧
    (∀ c a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).dG c a b) p) ∧
    (∀ a, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).T1 a) p) ∧
    (∀ a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).T2 a b) p) ∧
    (∀ a, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).P a) p) ∧
    (∀ a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).dP a b) p) ∧
    ContinuousAt (fun q => (Jp (vS s M Lam) δ q).lam) p := by
  have hO : IsOpen (pgChart M Lam) := isOpen_pgChart (M := M) (Lam := Lam)
  have sn : ContinuousAt (fun q : ℝ × X => q.2) p := continuousAt_snd
  have fs : ContinuousAt (fun q : ℝ × X => q.1) p := continuousAt_fst
  have cs : ∀ {f : X → ℝ}, Continuous f → ContinuousAt (fun q : ℝ × X => f q.2) p :=
    fun hf => hf.continuousAt.comp sn
  have cgi : ∀ a b, ContinuousAt (fun q : ℝ × X => gi (vS s M Lam) a b q.2) p := fun a b =>
    ContinuousAt.comp (g := gi (vS s M Lam) a b) (f := fun q : ℝ × X => q.2)
      (((gi_contDiffOn_pg (s := s) (M := M) (Lam := Lam) a b).continuousOn).continuousAt
        (hO.mem_nhds hp)) sn
  have cdgi : ∀ c a b, ContinuousAt (fun q : ℝ × X => pd c (gi (vS s M Lam) a b) q.2) p := fun c a b =>
    ContinuousAt.comp (g := fun y => pd c (gi (vS s M Lam) a b) y) (f := fun q : ℝ × X => q.2)
      (pd_contAt_of_contDiffOn hO (gi_contDiffOn_pg (s := s) (M := M) (Lam := Lam) a b) c hp) sn
  have hT : ∀ a, (fun q : ℝ × X => pd a Tc q.2) = fun _ => if a = 0 then (1 : ℝ) else 0 :=
    fun a => funext fun q => pdT a q.2
  refine ⟨fun a b => ?_, fun c a b => ?_, fun a => ?_, fun a b => ?_, fun a => ?_, fun a b => ?_, ?_⟩
  · exact (cgi a b).add (fs.mul (cs (hV.cG a b).continuous))
  · exact (cdgi c a b).add (fs.mul (cs (pd_cont (hV.cG a b) c)))
  · show ContinuousAt (fun q : ℝ × X => pd a Tc q.2 + q.1 * pd a δ.T q.2) p
    rw [show (fun q : ℝ × X => pd a Tc q.2 + q.1 * pd a δ.T q.2) =
      fun q => (if a = 0 then (1 : ℝ) else 0) + q.1 * pd a δ.T q.2 from funext fun q => by rw [pdT]]
    exact continuousAt_const.add (fs.mul (cs (pd_cont hV.cT a)))
  · show ContinuousAt (fun q : ℝ × X => (j0 (vS s M Lam) q.2).T2 a b + q.1 * pd a (fun y => pd b δ.T y) q.2) p
    simp only [T2_j0, Pi.zero_apply, zero_add]
    exact fs.mul (cs (pd_cont (pd_smooth hV.cT b) a))
  · show ContinuousAt (fun q : ℝ × X => (0 : ℝ) + q.1 * δ.P a q.2) p
    exact continuousAt_const.add (fs.mul (cs (hV.cP a).continuous))
  · show ContinuousAt (fun q : ℝ × X => (0 : ℝ) + q.1 * pd a (δ.P b) q.2) p
    exact continuousAt_const.add (fs.mul (cs (pd_cont (hV.cP b) a)))
  · show ContinuousAt (fun q : ℝ × X => (0 : ℝ) + q.1 * δ.lam q.2) p
    exact continuousAt_const.add (fs.mul (cs hV.cl.continuous))

/-- a uniform `ε`-window over `Kc` in which `det G < 0` and `Q > 0` along the variation. -/
lemma window_pg (hV : VarPG M Lam δ Kc) : ∀ᶠ ε in nhds (0 : ℝ), ∀ x ∈ Kc,
    det4 (Jp (vS s M Lam) δ (ε, x)).G < 0 ∧
      0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ (ε, x)).G a b * (Jp (vS s M Lam) δ (ε, x)).T1 a *
        (Jp (vS s M Lam) δ (ε, x)).T1 b := by
  refine hV.hK.eventually_forall_of_forall_eventually fun x hx => ?_
  have hxD := hV.hKD hx
  obtain ⟨cG, -, cT1, -⟩ := Jp_cont_pg (s := s) hV (p := (0, x)) hxD
  have h0 : Jp (vS s M Lam) δ (0, x) = j0 (vS s M Lam) x := jline_zero _ _
  have hdet := cont_det (Jp (vS s M Lam) δ) (0, x) cG
  have hq : ContinuousAt (fun q => -∑ a, ∑ b, (Jp (vS s M Lam) δ q).G a b *
      (Jp (vS s M Lam) δ q).T1 a * (Jp (vS s M Lam) δ q).T1 b) (0, x) :=
    (cfs fun a _ => cfs fun b _ => ((cG a b).mul (cT1 a)).mul (cT1 b)).neg
  have e1 := hdet.eventually (gt_mem_nhds (a := (0 : ℝ)) (by
    show det4 (Jp (vS s M Lam) δ (0, x)).G < 0
    rw [h0]
    exact SPINE4.S18.det_inverse_neg_pg (M := M) (Lam := Lam) (v := vS s M Lam) hxD))
  have e2 := hq.eventually (lt_mem_nhds (a := (0 : ℝ)) (by
    show (0 : ℝ) < -∑ a, ∑ b, (Jp (vS s M Lam) δ (0, x)).G a b *
      (Jp (vS s M Lam) δ (0, x)).T1 a * (Jp (vS s M Lam) δ (0, x)).T1 b
    rw [h0, q_j0]
    norm_num))
  exact e1.and e2

/-! ## 2. Continuity of the carriers in `(ε,x)` -/

/-- continuity in `(ε,x)` of `Sg` and the four carriers, where `det G < 0` and `Q > 0` along the variation. -/
lemma carriers_cont_pg (hV : VarPG M Lam δ Kc) {p : ℝ × X} (hp : p.2 ∈ pgChart M Lam)
    (hdn : det4 (Jp (vS s M Lam) δ p).G < 0)
    (hqp : 0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ p).G a b * (Jp (vS s M Lam) δ p).T1 a *
      (Jp (vS s M Lam) δ p).T1 b) :
    ContinuousAt (fun q => Sg (Jp (vS s M Lam) δ q).G) p ∧
    ContinuousAt (fun q : ℝ × X => aL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => cL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => pL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => bL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => rq (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p := by
  obtain ⟨cG, cdG, cT1, cT2, -, -, -⟩ := Jp_cont_pg (s := s) hV hp
  have hQ : (Jp (vS s M Lam) δ p).Q ≠ 0 := (Real.sqrt_pos.mpr hqp).ne'
  have cA := cont_A (Jp (vS s M Lam) δ) p cG cdG cT1 cT2 hdn.ne hQ
  have cGm := cont_Gm (Jp (vS s M Lam) δ) p cG cdG hdn.ne
  have cnu := cont_nu (Jp (vS s M Lam) δ) p cG cT1 hQ
  have sn : ContinuousAt (fun q : ℝ × X => q.2) p := continuousAt_snd
  have fs : ContinuousAt (fun q : ℝ × X => q.1) p := continuousAt_fst
  have cP : ∀ c, ContinuousAt (fun q : ℝ × X => δ.P c q.2) p := fun c => (hV.cP c).continuous.continuousAt.comp sn
  have cdP : ∀ b c, ContinuousAt (fun q : ℝ × X => pd b (δ.P c) q.2) p := fun b c =>
    (pd_cont (hV.cP c) b).continuousAt.comp sn
  have hO : IsOpen (pgChart M Lam) := isOpen_pgChart (M := M) (Lam := Lam)
  have cgi : ∀ a b, ContinuousAt (fun q : ℝ × X => gi (vS s M Lam) a b q.2) p := fun a b =>
    ContinuousAt.comp (g := gi (vS s M Lam) a b) (f := fun q : ℝ × X => q.2)
      (((gi_contDiffOn_pg (s := s) (M := M) (Lam := Lam) a b).continuousOn).continuousAt
        (hO.mem_nhds hp)) sn
  have cdG0 : ∀ a b, ContinuousAt (fun q : ℝ × X => δ.G a b q.2) p := fun a b =>
    (hV.cG a b).continuous.continuousAt.comp sn
  have cT0 : ∀ a, ContinuousAt (fun q : ℝ × X => pd a Tc q.2) p := fun a => by
    rw [show (fun q : ℝ × X => pd a Tc q.2) = fun _ => if a = 0 then (1 : ℝ) else 0
      from funext fun q => pdT a q.2]
    exact continuousAt_const
  have cdT : ∀ a, ContinuousAt (fun q : ℝ × X => pd a δ.T q.2) p := fun a =>
    (pd_cont hV.cT a).continuousAt.comp sn
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · unfold Sg
    exact ((cont_det _ p cG).neg.sqrt).inv₀ (Real.sqrt_pos.mpr (neg_pos.mpr hdn)).ne'
  · show ContinuousAt (fun q => ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 *
      (Jp (vS s M Lam) δ q).A y) p
    exact cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cA y)
  · show ContinuousAt (fun q => ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 * δ.P y q.2) p
    exact cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cP y)
  · show ContinuousAt (fun q => (∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * (pd x (δ.P y) q.2 -
      ∑ d, (Jp (vS s M Lam) δ q).Gm d x y * δ.P d q.2)) -
        ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 * (Jp (vS s M Lam) δ q).A y) p
    exact (cfs fun x _ => cfs fun y _ => (cG x y).mul ((cdP x y).sub (cfs fun d _ => (cGm d x y).mul (cP d)))).sub
      (cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cA y))
  · show ContinuousAt (fun q => ∑ x, (Jp (vS s M Lam) δ q).nu x * δ.P x q.2) p
    exact cfs fun x _ => (cnu x).mul (cP x)
  · show ContinuousAt (fun q : ℝ × X =>
      (-∑ a, ∑ b, (δ.G a b q.2 * pd a Tc q.2 * pd b Tc q.2 +
        gi (vS s M Lam) a b q.2 * pd a δ.T q.2 * pd b Tc q.2 +
        gi (vS s M Lam) a b q.2 * pd a Tc q.2 * pd b δ.T q.2)) +
      q.1 * (-∑ a, ∑ b, (δ.G a b q.2 * pd a δ.T q.2 * pd b Tc q.2 +
        δ.G a b q.2 * pd a Tc q.2 * pd b δ.T q.2 +
        gi (vS s M Lam) a b q.2 * pd a δ.T q.2 * pd b δ.T q.2)) +
      q.1 ^ 2 * (-∑ a, ∑ b, δ.G a b q.2 * pd a δ.T q.2 * pd b δ.T q.2)) p
    exact (((cfs fun a _ => cfs fun b _ => ((((cdG0 a b).mul (cT0 a)).mul (cT0 b)).add
      (((cgi a b).mul (cdT a)).mul (cT0 b))).add (((cgi a b).mul (cT0 a)).mul (cdT b))).neg).add
      (fs.mul (cfs fun a _ => cfs fun b _ => ((((cdG0 a b).mul (cdT a)).mul (cT0 b)).add
        (((cdG0 a b).mul (cT0 a)).mul (cdT b))).add (((cgi a b).mul (cdT a)).mul (cdT b))).neg)).add
      ((fs.pow 2).mul (cfs fun a _ => cfs fun b _ => ((cdG0 a b).mul (cdT a)).mul (cdT b)).neg)

/-! ## 3. The Lipschitz bound (F5) -/

/-- **F5, the Lipschitz bound on the enlarged chart**: `|Phi(ε,x)| ≤ C |ε|` uniformly on the compact support,
for `|ε|` inside the window.  (A7's `lip_bound` with `VarOK` replaced by the smooth class `VarPG` and the
static chart by `D6 (pgRadii M Lam)`.) -/
lemma lip_bound_pg (hV : VarPG M Lam δ Kc) (mu gam K' : ℝ) {W F : ℝ → ℝ} {dF0' : ℝ}
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0' 0) (hF0 : F 0 = 0) :
    ∃ e > 0, ∃ C, ∀ x ∈ Kc, ∀ ε : ℝ, |ε| < e → |Phi mu gam K' W F (vS s M Lam) δ (ε, x)| ≤ C * |ε| := by
  obtain ⟨e0, he0, hwin⟩ := Metric.eventually_nhds_iff.mp (window_pg (s := s) hV)
  set e2 := min (e0 / 2) 1 with he2
  have e2pos : 0 < e2 := lt_min (by linarith) one_pos
  have e2le : e2 ≤ 1 := min_le_right _ _
  set S := Set.Icc (-e2) e2 ×ˢ Kc
  have hSc : IsCompact S := isCompact_Icc.prod hV.hK
  have hgood : ∀ p ∈ S, p.2 ∈ pgChart M Lam ∧ det4 (Jp (vS s M Lam) δ p).G < 0 ∧
      0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ p).G a b * (Jp (vS s M Lam) δ p).T1 a *
        (Jp (vS s M Lam) δ p).T1 b := by
    rintro ⟨ε, x⟩ ⟨⟨h1, h2⟩, hx⟩
    have hd : dist ε 0 < e0 := by
      rw [Real.dist_eq, sub_zero, abs_lt]; constructor <;> linarith [min_le_left (e0 / 2) 1]
    exact ⟨hV.hKD hx, hwin hd x hx⟩
  have cc := fun p (hp : p ∈ S) => carriers_cont_pg (s := s) hV (hgood p hp).1 (hgood p hp).2.1 (hgood p hp).2.2
  obtain ⟨BS, hBS⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).1.continuousWithinAt
  obtain ⟨Ba, hBa⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.1.continuousWithinAt
  obtain ⟨Bc, hBc⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.1.continuousWithinAt
  obtain ⟨Bp, hBp⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.1.continuousWithinAt
  obtain ⟨Bb, hBb⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.2.1.continuousWithinAt
  obtain ⟨Br, hBr⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.2.2.continuousWithinAt
  obtain ⟨Bl, hBl⟩ := hV.hK.exists_bound_of_continuousOn hV.cl.continuous.continuousOn
  obtain ⟨dW, hdW, hWs⟩ := small_W hW hW0
  obtain ⟨dF, hdF, hFs⟩ := small_F hF hF0
  set e := min e2 (min (dW / (|K'| * Real.sqrt |Bc| + 1)) (dF / (|Bp| + 1)))
  have epos : 0 < e := lt_min e2pos (lt_min (div_pos hdW (by positivity)) (div_pos hdF (by positivity)))
  refine ⟨e, epos, |BS| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2 + |Ba| + |K'| * Real.sqrt |Bc| +
    |gam| * ((|dF0'| + 1) * |Bp|) + |Bl| * |Bb|), fun x hx ε hε => ?_⟩
  have hεe2 : |ε| ≤ e2 := le_trans hε.le (min_le_left _ _)
  have hε1 : |ε| ≤ 1 := hεe2.trans e2le
  have hpS : ((ε, x) : ℝ × X) ∈ S := ⟨⟨by linarith [neg_abs_le ε], by linarith [le_abs_self ε]⟩, hx⟩
  have bS := (hBS _ hpS).trans (le_abs_self BS)
  have ba := (hBa _ hpS).trans (le_abs_self Ba)
  have bc := (hBc _ hpS).trans (le_abs_self Bc)
  have bp := (hBp _ hpS).trans (le_abs_self Bp)
  have bb := (hBb _ hpS).trans (le_abs_self Bb)
  have br := (hBr _ hpS).trans (le_abs_self Br)
  have bl := (hBl x hx).trans (le_abs_self Bl)
  simp only [Real.norm_eq_abs] at bS ba bc bp bb br bl
  have hq := (hgood _ hpS).2.2
  unfold Phi Jp at *
  simp only at bS ba bc bp bb br hq ⊢
  rw [Ldens_line mu gam K' W F (j0 (vS s M Lam) x) (kj δ x) rfl rfl ε]
  set j := j0 (vS s M Lam) x
  set k := kj δ x
  have hl0 : j.lam = 0 := rfl
  have hqe : -∑ a, ∑ b, (jline j k ε).G a b * (jline j k ε).T1 a * (jline j k ε).T1 b =
      1 + ε * rq j k ε := by
    rw [q_line, q_j0]
  have hQ1 : |(jline j k ε).Q - 1| ≤ |ε| * |Br| := by
    have := sqrt_sub_one_le hq.le
    simp only [Jet.Q, Qf] at this ⊢
    rw [hqe] at this ⊢
    calc _ ≤ |1 + ε * rq j k ε - 1| := this
      _ = |ε| * |rq j k ε| := by rw [show 1 + ε * rq j k ε - 1 = ε * rq j k ε by ring, abs_mul]
      _ ≤ |ε| * |Br| := mul_le_mul_of_nonneg_left br (abs_nonneg ε)
  have t1 : |mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K')| ≤ |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2) := by
    rw [show mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K') = mu ^ 2 / (2 * K') * ((jline j k ε).Q - 1) ^ 2 by ring,
      abs_mul, abs_pow]
    have h2 : |(jline j k ε).Q - 1| ^ 2 ≤ (|ε| * |Br|) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) hQ1 2
    have h3 : (|ε| * |Br|) ^ 2 ≤ |ε| * |Br| ^ 2 := by
      rw [mul_pow]
      exact mul_le_mul_of_nonneg_right (by nlinarith [hε1, abs_nonneg ε]) (sq_nonneg _)
    calc |mu ^ 2 / (2 * K')| * |(jline j k ε).Q - 1| ^ 2 ≤ |mu ^ 2 / (2 * K')| * (|ε| * |Br| ^ 2) :=
          mul_le_mul_of_nonneg_left (h2.trans h3) (abs_nonneg _)
      _ = _ := by ring
  have t2 : |ε * aL j k ε| ≤ |ε| * |Ba| := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left ba (abs_nonneg ε)
  have hsq : Real.sqrt (ε ^ 2 * cL j k ε) ≤ |ε| * Real.sqrt |Bc| := by
    calc Real.sqrt (ε ^ 2 * cL j k ε) ≤ Real.sqrt (ε ^ 2 * |Bc|) :=
          Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left ((le_abs_self _).trans bc) (sq_nonneg ε))
      _ = |ε| * Real.sqrt |Bc| := by rw [Real.sqrt_mul (sq_nonneg ε), Real.sqrt_sq_eq_abs]
  have hyW : |K' * Real.sqrt (ε ^ 2 * cL j k ε)| ≤ |ε| * (|K'| * Real.sqrt |Bc|) := by
    rw [abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
    calc |K'| * Real.sqrt (ε ^ 2 * cL j k ε) ≤ |K'| * (|ε| * Real.sqrt |Bc|) :=
          mul_le_mul_of_nonneg_left hsq (abs_nonneg _)
      _ = _ := by ring
  have t3 : |W (K' * Real.sqrt (ε ^ 2 * cL j k ε))| ≤ |ε| * (|K'| * Real.sqrt |Bc|) := by
    refine (hWs _ ?_).trans hyW
    have hlt : |ε| < dW / (|K'| * Real.sqrt |Bc| + 1) :=
      lt_of_lt_of_le hε ((min_le_right _ _).trans (min_le_left _ _))
    have hpos : 0 < |K'| * Real.sqrt |Bc| + 1 := by positivity
    rw [lt_div_iff₀ hpos] at hlt
    nlinarith [abs_nonneg ε, mul_nonneg (abs_nonneg K') (Real.sqrt_nonneg |Bc|)]
  have hyF : |ε * pL j k ε| ≤ |ε| * |Bp| := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left bp (abs_nonneg ε)
  have t4 : |gam * F (ε * pL j k ε)| ≤ |ε| * (|gam| * ((|dF0'| + 1) * |Bp|)) := by
    have hlt : |ε| < dF / (|Bp| + 1) := lt_of_lt_of_le hε ((min_le_right _ _).trans (min_le_right _ _))
    rw [lt_div_iff₀ (by positivity)] at hlt
    have hsm : |ε * pL j k ε| < dF := by nlinarith [abs_nonneg ε, abs_nonneg Bp]
    have := hFs _ hsm
    rw [abs_mul]
    calc |gam| * |F (ε * pL j k ε)| ≤ |gam| * ((|dF0'| + 1) * (|ε| * |Bp|)) :=
          mul_le_mul_of_nonneg_left (this.trans (mul_le_mul_of_nonneg_left hyF (by positivity))) (abs_nonneg _)
      _ = _ := by ring
  have t5 : |(j.lam + ε * k.lam) * (ε * bL j k ε)| ≤ |ε| * (|Bl| * |Bb|) := by
    rw [hl0, zero_add, abs_mul, abs_mul, abs_mul]
    have hk : |k.lam| ≤ |Bl| := by simpa [k, kj] using bl
    calc |ε| * |k.lam| * (|ε| * |bL j k ε|) ≤ |ε| * |Bl| * (1 * |Bb|) := by
          apply mul_le_mul (mul_le_mul_of_nonneg_left hk (abs_nonneg _))
            (mul_le_mul hε1 bb (abs_nonneg _) zero_le_one) (by positivity) (by positivity)
      _ = _ := by ring
  rw [abs_mul]
  have hsum : |mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K') + ε * aL j k ε -
      W (K' * Real.sqrt (ε ^ 2 * cL j k ε)) - gam * F (ε * pL j k ε) +
        (j.lam + ε * k.lam) * (ε * bL j k ε)| ≤
      |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2 + |Ba| + |K'| * Real.sqrt |Bc| +
        |gam| * ((|dF0'| + 1) * |Bp|) + |Bl| * |Bb|) := by
    have := abs_add_five (mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K')) (ε * aL j k ε)
      (-W (K' * Real.sqrt (ε ^ 2 * cL j k ε))) (-(gam * F (ε * pL j k ε)))
      ((j.lam + ε * k.lam) * (ε * bL j k ε))
    rw [abs_neg, abs_neg] at this
    calc _ = |mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K') + ε * aL j k ε +
          -W (K' * Real.sqrt (ε ^ 2 * cL j k ε)) + -(gam * F (ε * pL j k ε)) +
            (j.lam + ε * k.lam) * (ε * bL j k ε)| := by simp only [sub_eq_add_neg]
      _ ≤ _ := this
      _ ≤ _ := by
        have e : |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2 + |Ba| + |K'| * Real.sqrt |Bc| +
            |gam| * ((|dF0'| + 1) * |Bp|) + |Bl| * |Bb|) = |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2) + |ε| * |Ba| +
            |ε| * (|K'| * Real.sqrt |Bc|) + |ε| * (|gam| * ((|dF0'| + 1) * |Bp|)) + |ε| * (|Bl| * |Bb|) := by ring
        rw [e]; linarith [t1, t2, t3, t4, t5]
  calc |Sg (jline j k ε).G| * |_| ≤ |BS| * (|ε| * _) := mul_le_mul bS hsum (abs_nonneg _) (abs_nonneg _)
    _ = _ := by ring

/-! ## 4. `Phi` off the support, and continuity in `x` (F4) -/

/-- outside the support the varied jet is the background jet (A7's `jline_off` with `VarPG`). -/
lemma jline_off_pg (hV : VarPG M Lam δ Kc) {x : X} (hx : x ∉ Kc) (ε : ℝ) :
    jline (j0 (vS s M Lam) x) (kj δ x) ε = jline (j0 (vS s M Lam) x) (kj δ x) 0 := by
  have hG := fun a b => ev_zero (hV.sG a b) hx
  have hT := ev_zero hV.sT hx
  have hP := fun c => ev_zero (hV.sP c) hx
  have hl := ev_zero hV.sl hx
  have e1 : ∀ a b, δ.G a b x = 0 := fun a b => (hG a b).self_of_nhds
  have e2 : ∀ c a b, pd c (δ.G a b) x = 0 := fun c a b => pd_ev_zero (hG a b) c
  have e3 : ∀ a, pd a δ.T x = 0 := fun a => pd_ev_zero hT a
  have e4 : ∀ a b, pd a (fun y => pd b δ.T y) x = 0 := fun a b => pd_ev_zero (pd_ev_zero' hT b) a
  have e5 : ∀ c, δ.P c x = 0 := fun c => (hP c).self_of_nhds
  have e6 : ∀ b c, pd b (δ.P c) x = 0 := fun b c => pd_ev_zero (hP c) b
  have e7 : δ.lam x = 0 := hl.self_of_nhds
  simp only [jline, kj, e1, e2, e3, e4, e5, e6, e7, mul_zero]
  congr 1
  funext a b; simp [lineM]

lemma Phi_off_pg (mu gam K' : ℝ) {W F : ℝ → ℝ} (hV : VarPG M Lam δ Kc) {x : X} (hx : x ∉ Kc) (ε : ℝ) :
    Phi mu gam K' W F (vS s M Lam) δ (ε, x) = Phi mu gam K' W F (vS s M Lam) δ (0, x) := by
  unfold Phi Jp; simp only; rw [jline_off_pg hV hx ε]

/-- **F4, continuity of the density on the enlarged chart**: A7's `Phi_cont` with `VarOK` replaced by the
smooth class `VarPG` and the static chart by `D6 (pgRadii M Lam)`. -/
lemma Phi_cont_pg (mu K' : ℝ) {W F : ℝ → ℝ} (hWc : Continuous W) (hFc : Continuous F) (hW0 : W 0 = 0)
    (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc) {ε : ℝ}
    (hε : ∀ x ∈ Kc, det4 (Jp (vS s M Lam) δ (ε, x)).G < 0 ∧ 0 < -∑ a, ∑ b,
      (Jp (vS s M Lam) δ (ε, x)).G a b * (Jp (vS s M Lam) δ (ε, x)).T1 a *
        (Jp (vS s M Lam) δ (ε, x)).T1 b) :
    Continuous (fun x => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) := by
  refine continuous_iff_continuousAt.2 fun x => ?_
  by_cases hx : x ∈ Kc
  · have hxD := hV.hKD hx
    obtain ⟨cG, cdG, cT1, cT2, cP, cdP, cl⟩ := Jp_cont_pg (s := s) hV (p := (ε, x)) hxD
    have hi : ContinuousAt (fun y : X => ((ε, y) : ℝ × X)) x := (continuous_const.prodMk continuous_id).continuousAt
    have hdn := (hε x hx).1
    have hQ : (Jp (vS s M Lam) δ (ε, x)).Q ≠ 0 := (Real.sqrt_pos.mpr (hε x hx).2).ne'
    exact cont_Ldens (fun y : X => Jp (vS s M Lam) δ (ε, y)) x (fun a b => (cG a b).comp hi)
      (fun c a b => (cdG c a b).comp hi) (fun a => (cT1 a).comp hi) (fun a b => (cT2 a b).comp hi) hdn.ne hQ
      mu gam K' hWc hFc (fun a => (cP a).comp hi) (fun a b => (cdP a b).comp hi) (cl.comp hi) hdn
  · have hO : IsOpen Kcᶜ := hV.hK.isClosed.isOpen_compl
    refine (continuousAt_const (y := (0 : ℝ))).congr ?_
    filter_upwards [hO.mem_nhds hx] with y hy
    rw [Phi_off_pg mu gam K' hV hy ε, Phi_zero mu gam K' hW0 hF0]

/-! ## 5. Derivative at `ε = 0`, and continuity of the derivative -/

lemma Dfv_eq_pg (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc) :
    (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) =
      fun x => ∑ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x := by
  funext x
  by_cases hxD : x ∈ pgChart M Lam
  · rw [chart_identity_pg mu gam K' W F dF0 hW hW0 hF hF0 hs δ
      (fun c => (hV.cP c).differentiable (by simp)) hxD]
    obtain ⟨hELg, -, hELP, hELlam⟩ :=
      SPINE4.S18.matter_action_EL_pg (s := s) (M := M) (Lam := Lam) mu gam K' W F dF0 hW hW0 hF hF0 hxD
    simp only [hELg, hELP, hELlam, zero_mul, Finset.sum_const_zero, add_zero, zero_add]
  · have hxK : x ∉ Kc := fun h => hxD (hV.hKD h)
    rw [Dfv_off_pg mu gam K' W F hV hxK]
    simp [pd_ev_zero (Jfl_ev_zero_pg (gam := gam) (dF0 := dF0) hV _ hxK)]

lemma Phi_hasDeriv_pg (mu K' : ℝ) {W F : ℝ → ℝ} (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (hV : VarPG M Lam δ Kc) (x : X) :
    HasDerivAt (fun ε => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) (Dfv mu gam K' W F (vS s M Lam) δ x) 0 := by
  by_cases hxD : x ∈ pgChart M Lam
  · have hq : 0 < -∑ a, ∑ b, (j0 (vS s M Lam) x).G a b * (j0 (vS s M Lam) x).T1 a *
        (j0 (vS s M Lam) x).T1 b := by
      rw [q_j0]; norm_num
    have h := first_var_line (j0 _ x) (kj δ x) mu gam K' W F dF0 hW hF rfl rfl
      (SPINE4.S18.det_inverse_neg_pg (M := M) (Lam := Lam) (v := vS s M Lam) hxD) hq
    unfold Dfv
    rw [h.deriv]; exact h
  · have hxK : x ∉ Kc := fun h => hxD (hV.hKD h)
    rw [Dfv_off_pg mu gam K' W F hV hxK]
    have : (fun ε => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) =
        fun _ => Phi mu gam K' W F (vS s M Lam) δ (0, x) := funext fun ε => Phi_off_pg mu gam K' hV hxK ε
    rw [this]; exact hasDerivAt_const _ _

lemma Dfv_cont_pg (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc) :
    Continuous (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) := by
  rw [Dfv_eq_pg hs mu K' W F hW hW0 hF hF0 hV]
  exact continuous_finsetSum _ fun b _ => pdJ_cont_pg hV b

/-! ## 6. The interchange (F6) -/

/-- **F6, the A7-`Phi` interchange on the enlarged chart**: for every smooth compactly supported variation
whose support lies in a compact inside `D6 (pgRadii M Lam)`, the derivative at `0` of the integrated density
is the integral of its derivative.  This is A7's `action_hasDeriv` with `VarOK` replaced by `VarPG`. -/
theorem action_hasDeriv_pg (hs : s ^ 2 = 1) (mu K' : ℝ) {W F : ℝ → ℝ} (hWc : Continuous W)
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc) :
    HasDerivAt (fun ε => ∫ x, Phi mu gam K' W F (vS s M Lam) δ (ε, x))
      (∫ x, Dfv mu gam K' W F (vS s M Lam) δ x) 0 := by
  obtain ⟨e, he, C, hC⟩ := lip_bound_pg (s := s) hV mu gam K' hW hW0 hF hF0
  obtain ⟨e0, he0, hwin⟩ := Metric.eventually_nhds_iff.mp (window_pg (s := s) hV)
  set e1 := min e e0
  have he1 : 0 < e1 := lt_min he he0
  set L : ℝ →L[ℝ] ℝ →L[ℝ] ℝ := ContinuousLinearMap.smulRightL ℝ ℝ ℝ 1
  have hDc := Dfv_cont_pg (gam := gam) hs mu K' W F hW hW0 hF hF0 hV
  have hDint : MeasureTheory.Integrable (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) := by
    rw [Dfv_eq_pg hs mu K' W F hW hW0 hF hF0 hV]
    exact MeasureTheory.integrable_finset_sum _ fun b _ => (pdJ_cont_pg hV b).integrable_of_hasCompactSupport
      (hV.hK.of_isClosed_subset (isClosed_tsupport _) (pdJ_supp_pg hV b))
  have hbound : MeasureTheory.Integrable (Kc.indicator fun _ => C) :=
    (continuousOn_const.integrableOn_compact hV.hK).integrable_indicator hV.hK.measurableSet
  obtain ⟨-, key⟩ := hasFDerivAt_integral_of_dominated_loc_of_lip' (μ := MeasureTheory.volume)
    (F := fun ε x => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) (x₀ := (0 : ℝ))
    (F' := fun x => L (Dfv mu gam K' W F (vS s M Lam) δ x)) (bound := Kc.indicator fun _ => C)
    (s := Metric.ball 0 e1) (Metric.ball_mem_nhds 0 he1)
    (fun ε hε => (Phi_cont_pg mu K' hWc hFc hW0 hF0 hV
      (hwin (lt_of_lt_of_le (Metric.mem_ball.mp hε) (min_le_right _ _)))).aestronglyMeasurable)
    (by simp only [Phi_zero mu gam K' hW0 hF0]; exact MeasureTheory.integrable_zero _ _ _)
    ((L.continuous.comp hDc).aestronglyMeasurable)
    (Filter.Eventually.of_forall fun x ε hε => by
      have hε' : |ε| < e := by
        have := Metric.mem_ball.mp hε; rw [Real.dist_eq, sub_zero] at this
        exact lt_of_lt_of_le this (min_le_left _ _)
      rw [Phi_zero mu gam K' hW0 hF0, sub_zero, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs]
      by_cases hx : x ∈ Kc
      · rw [Set.indicator_of_mem hx]; exact hC x hx ε hε'
      · rw [Set.indicator_of_notMem hx, Phi_off_pg mu gam K' hV hx ε, Phi_zero mu gam K' hW0 hF0]; simp)
    hbound (Filter.Eventually.of_forall fun x => (Phi_hasDeriv_pg mu K' hW hF hV x).hasFDerivAt)
  rw [hasDerivAt_iff_hasFDerivAt]
  rw [ContinuousLinearMap.integral_comp_comm L hDint] at key
  exact key

/-! ## 7. The bridge, integrated: `FEQ1.dSm = ∫ A7.Phi` (F7) -/

/-- **F7.** The FEQ1-vocabulary matter action difference is the integral of A7's `Phi`: the two
vocabularies are looking at the same integrand, with the bridge `Phi_eq_vj` applied pointwise inside the
support and `vj_off` plus `Ldens_j0_zero` outside it. -/
theorem dSm_eq_integral_Phi (mu gam K : ℝ) (W F : ℝ → ℝ) (hW0 : W 0 = 0) (hF0 : F 0 = 0)
    (hV : VarPG M Lam δ Kc) (ε : ℝ) :
    FEQ1.dSm mu gam K W F (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε =
      ∫ x, Phi mu gam K W F (vS s M Lam) δ (ε, x) := by
  unfold FEQ1.dSm
  congr 1
  funext x
  by_cases hx : x ∈ Kc
  · have hxD := hV.hKD hx
    rw [Phi_eq_vj mu gam K W F hV hxD ε, bj_eq_j0, Ldens_j0_zero mu gam K W F hW0 hF0]
    ring
  · rw [vj_off hV hx ε, bj_eq_j0, Ldens_j0_zero mu gam K W F hW0 hF0,
      Phi_off_pg mu gam K hV hx ε, Phi_zero mu gam K hW0 hF0]
    ring

/-! ## 8. The two vocabularies' first-variation values are one number (F8) -/

/-- **F8.** FEQ1's first-variation value `∫ DmVal` equals A7's `∫ Dfv` on the enlarged chart: both are the
derivative at `0` of the same function `FEQ1.dSm`, by F7 and the interchange F6. -/
theorem first_variation_value_bridge (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0' : ℝ}
    (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0' 0) (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    ∫ x, FEQ1.DmVal mu gam K W F dF0' (gi (vS s M Lam)) Tc FEQ1.lam0 δ x =
      ∫ x, Dfv mu gam K W F (vS s M Lam) δ x := by
  have h1 : HasDerivAt (fun ε => FEQ1.dSm mu gam K W F (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε)
      (∫ x, FEQ1.DmVal mu gam K W F dF0' (gi (vS s M Lam)) Tc FEQ1.lam0 δ x) 0 :=
    matter_hasDeriv_pg mu gam K hWc hFc hW hW0 hF hF0 hV hsym
  have h2 : HasDerivAt (fun ε => FEQ1.dSm mu gam K W F (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε)
      (∫ x, Dfv mu gam K W F (vS s M Lam) δ x) 0 := by
    have hfun : (fun ε => FEQ1.dSm mu gam K W F (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε) =
        fun ε => ∫ x, Phi mu gam K W F (vS s M Lam) δ (ε, x) :=
      funext fun ε => dSm_eq_integral_Phi mu gam K W F hW0 hF0 hV ε
    rw [hfun]
    exact action_hasDeriv_pg (gam := gam) hs mu K W F hWc hFc hW hW0 hF hF0 hV
  exact h1.unique h2

/-! ## 9. A7's main theorem on the enlarged chart (F9) -/

/-- **F9, A7's main theorem (D41) on the enlarged chart**: the stealth hole makes the action of (A)
stationary on `D6 (pgRadii M Lam)` — the matter interchange is proved (F6), the matter first variation of
the integrated density vanishes (`matter_first_variation_zero_pg`), and the gravitational first variation is
the wave-4 derived zero (`gravity_first_variation_zero_pg`). -/
theorem stealth_action_stationary_pg (hs : s ^ 2 = 1) (mu K' : ℝ) {W F : ℝ → ℝ} (hWc : Continuous W)
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) (dSgrav : Var → ℝ) (hH : HilbertIntegratedPG s M Lam K' dSgrav)
    (hV : VarPG M Lam δ Kc) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => ∫ x, Phi mu gam K' W F (vS s M Lam) δ (ε, x)) 0 0 ∧ dSgrav δ = 0 ∧
      dSgrav δ + deriv (fun ε => ∫ x, Phi mu gam K' W F (vS s M Lam) δ (ε, x)) 0 = 0 := by
  have h := action_hasDeriv_pg (gam := gam) hs mu K' W F hWc hFc hW hW0 hF hF0 hV
  rw [matter_first_variation_zero_pg hs mu K' W F hW hW0 hF hF0 hV] at h
  have hgz : dSgrav δ = 0 := by
    rw [hH δ Kc hV hsym]
    exact (gravity_first_variation_zero_pg (s := s) (M := M) (Lam := Lam) hs hV hsym K').deriv
  exact ⟨h, hgz, by rw [h.deriv, hgz, add_zero]⟩

#print axioms Jp_cont_pg
#print axioms window_pg
#print axioms carriers_cont_pg
#print axioms lip_bound_pg
#print axioms jline_off_pg
#print axioms Phi_off_pg
#print axioms Phi_cont_pg
#print axioms Dfv_eq_pg
#print axioms Phi_hasDeriv_pg
#print axioms Dfv_cont_pg
#print axioms action_hasDeriv_pg
#print axioms dSm_eq_integral_Phi
#print axioms first_variation_value_bridge
#print axioms stealth_action_stationary_pg

end QW5.S18Phi
