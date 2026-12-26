import LCC12_Helper
import LCC8_Limit
/-! E4 to E6: the slow limit of the action on record with its helper, the law of galaxies from it, and bodies at rest in it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2

/-- the helper's part over s^2 at one place: m the bending, k its slopes, v the helper's spreading -/
noncomputable def aidS (G s : ℝ) (m : Tab) (k : Slopes) (v : ℝ) : ℝ :=
  vol (eta + s • m) * (4 * Theta (eta + s • m) k * (v / (LCC11.root (eta + s • m) * lapse (eta + s • m))) - 6 * (v / (LCC11.root (eta + s • m) * lapse (eta + s • m))) ^ 2) / (16 * Real.pi * G)

lemma root_eta : LCC11.root eta * lapse eta = 1 := by rw [root_lapse (by rw [eta_det]; norm_num) eta_neg, eta_vol]

lemma ca_root {T : Type*} [TopologicalSpace T] {g : T → Tab} {t : T} (hg : ContinuousAt g t) : ContinuousAt (fun z => LCC11.root (g z)) t := by
  have c : Continuous fun g : Tab => LCC11.root g := by
    unfold LCC11.root
    exact Real.continuous_sqrt.comp (Continuous.matrix_det (continuous_matrix fun i j => by simpa using continuous_id.matrix_elem i.succ j.succ))
  exact c.continuousAt.comp hg

lemma near_aid (G B : ℝ) {e : ℝ} (he : 0 < e) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ q ∈ (Box B ×ˢ Box3 B) ×ˢ Icc (-B) B,
    |aidS G s q.1.1 q.1.2 q.2 - (4 * Theta eta q.1.2 * q.2 - 6 * q.2 ^ 2) / (16 * Real.pi * G)| ≤ e := by
  have := unif (((box_compact B).prod (box3_compact B)).prod (isCompact_Icc (a := -B) (b := B)))
    (E := fun z : ℝ × ((Tab × Slopes) × ℝ) => aidS G z.1 z.2.1.1 z.2.1.2 z.2.2) (fun q _ => ?_) he
  · simpa only [aidS, bend_zero, eta_vol, root_eta, one_mul, div_one] using this
  · have hg : ContinuousAt (fun z : ℝ × ((Tab × Slopes) × ℝ) => eta + z.1 • z.2.1.1) (0, q) :=
      (continuous_const.add (continuous_fst.smul (continuous_fst.comp (continuous_fst.comp continuous_snd)))).continuousAt
    have n0 : (eta + (0 : ℝ) • q.1.1).det ≠ 0 := by simpa only [bend_zero] using eta_ne
    have n1 : (eta + (0 : ℝ) • q.1.1)⁻¹ 0 0 < 0 := by simpa only [bend_zero] using eta_neg
    have hv : ContinuousAt (fun z : ℝ × ((Tab × Slopes) × ℝ) => z.2.2) (0, q) := (continuous_snd.comp continuous_snd).continuousAt
    have hk : ∀ c a b, ContinuousAt (fun z : ℝ × ((Tab × Slopes) × ℝ) => z.2.1.2 c a b) (0, q) := fun c a b =>
      ((continuous_apply c).comp (continuous_snd.comp (continuous_fst.comp continuous_snd)) |>.matrix_elem a b).continuousAt
    have r0 : LCC11.root (eta + (0 : ℝ) • q.1.1) * lapse (eta + (0 : ℝ) • q.1.1) ≠ 0 := by rw [bend_zero, root_eta]; exact one_ne_zero
    have d := hv.div ((ca_root hg).mul (ca_lapse hg n0 n1)) r0
    unfold aidS
    exact ((ca_vol hg).mul (((continuousAt_const.mul (ca_theta hg n0 n1 hk)).mul d).sub (continuousAt_const.mul (d.pow 2)))).div_const _

lemma vent_smul (s : ℝ) (l : Space → Space) (x : Space) : vent (fun x => s • l x) x = s * vent l x := by
  unfold vent; rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e : (fun z => (s • l z) i) = fun z => s • l z i := funext fun z => by simp
  rw [e, fd_smul]; rfl

section
variable (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ)

lemma actAt_aid {s : ℝ} (hs : 0 < s) (l : Space → Space) (F : Fields) (x : Space) : actAt c n mu rb rc u s hs l F x =
    LCC8.actAt c { n with lam := 0 } mu rb rc u s hs F x + s ^ 2 * aidS c.G s (F.h x) (still F.h x) (vent l x) := by
  have a : actAt c n mu rb rc u s hs l F x = LCC8.actAt c { n with lam := 0 } mu rb rc u s hs F x + aid c.G (F.far s).h (fun x => s • l x) x := rfl
  rw [a]; congr 1
  unfold aid aidS
  rw [show (F.far s).h = fun z => eta + s • F.h z from rfl, still_far, theta_smul, vent_smul]
  ring

/-- the slow action with the helper's part -/
noncomputable def slowAll (l : Space → Space) (F : Fields) (x : Space) : ℝ := slow c { n with lam := 0 } rb rc F x + slowAid c.G F.h l x

lemma soft_bound {l : Space → Space} (hl : Soft l) : ∃ B : ℝ, 0 ≤ B ∧ ∀ x, |vent l x| ≤ B := by
  choose K hK using hl
  refine ⟨∑ i, (K i : ℝ), Finset.sum_nonneg fun i _ => (K i).2, fun x => ?_⟩
  unfold vent
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => ?_)
  have a := (fderiv ℝ (fun z => l z i) x).le_opNorm (EuclideanSpace.single i 1)
  have b := norm_fderiv_le_of_lipschitz ℝ (hK i) (x₀ := x)
  rw [PiLp.norm_single, norm_one, mul_one] at a
  exact (Real.norm_eq_abs _ ▸ a).trans b

lemma all_near {B e : ℝ} (hB : 0 ≤ B) (he : 0 < e) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ (hs : 0 < s) (l : Space → Space) (F : Fields) (x : Space), Good B F x → |vent l x| ≤ B →
    |actAt c n mu rb rc u s hs l F x - (cst c { n with lam := 0 } rb rc u s x + s ^ 2 * (n.kap * mu)) - s ^ 2 * slowAll c n rb rc l F x| ≤ s ^ 2 * (e * ((c0 c { n with lam := 0 } B + 2 + |n.kap|) * bd rb rc u x)) := by
  filter_upwards [LCC8.act_near c { n with lam := 0 } mu rb rc u hB he, near_aid c.G B he] with s a1 a2 hs l F x g v
  have b1 := a1 hs F x g
  have b2 := a2 ((F.h x, still F.h x), vent l x) ⟨⟨g.h, g.k⟩, abs_le.1 v⟩
  have s2 : 0 < s ^ 2 := by positivity
  rw [actAt_aid]
  unfold slowAll slowAid
  set r := LCC8.actAt c { n with lam := 0 } mu rb rc u s hs F x
  set E := aidS c.G s (F.h x) (still F.h x) (vent l x)
  set A := (4 * Theta eta (still F.h x) * vent l x - 6 * vent l x ^ 2) / (16 * Real.pi * c.G)
  set z := cst c { n with lam := 0 } rb rc u s x + s ^ 2 * (n.kap * mu)
  have id1 : r + s ^ 2 * E - z - s ^ 2 * (slow c { n with lam := 0 } rb rc F x + A) = (r - z - s ^ 2 * slow c { n with lam := 0 } rb rc F x) + s ^ 2 * (E - A) := by ring
  have t2 : |s ^ 2 * (E - A)| ≤ s ^ 2 * e := by rw [abs_mul, abs_of_pos s2]; exact mul_le_mul_of_nonneg_left b2 s2.le
  rw [id1]
  refine (abs_add_le _ _).trans ((add_le_add b1 t2).trans ?_)
  have w : 1 ≤ bd rb rc u x := by
    unfold bd; have h1 := abs_nonneg (rb x); have h2 := abs_nonneg (rc x); have h3 := abs_nonneg (rc x * u x); linarith
  have i : s ^ 2 * (e * ((c0 c { n with lam := 0 } B + 2 + |n.kap|) * bd rb rc u x)) - (s ^ 2 * (e * ((c0 c { n with lam := 0 } B + 1 + |n.kap|) * bd rb rc u x)) + s ^ 2 * e) = s ^ 2 * e * (bd rb rc u x - 1) := by ring
  have : 0 ≤ s ^ 2 * e * (bd rb rc u x - 1) := mul_nonneg (by positivity) (by linarith)
  have b1' : s ^ 2 * (e * ((c0 c { n with lam := 0 } B + 1 + |({ n with lam := 0 } : LCC2.Num).kap|) * bd rb rc u x)) = s ^ 2 * (e * ((c0 c { n with lam := 0 } B + 1 + |n.kap|) * bd rb rc u x)) := rfl
  rw [b1']; linarith

lemma vent_meas (l : Space → Space) : Measurable (vent l) := Finset.measurable_sum _ fun i _ => measurable_fderiv_apply_const ℝ _ _

lemma me_root {T : Type*} [MeasurableSpace T] {g : T → Tab} (hg : ∀ a b, Measurable fun z => g z a b) : Measurable fun z => LCC11.root (g z) := by
  unfold LCC11.root
  refine Measurable.sqrt ?_
  simp only [Matrix.det_apply']
  exact Finset.measurable_sum _ fun s _ => measurable_const.mul (Finset.measurable_prod _ fun i _ => hg _ _)

lemma all_meas {F : Fields} (hF : Fair F) (hb : LocallyIntegrable rb) (hc : LocallyIntegrable rc) (hu : LocallyIntegrable fun x => rc x * u x) (l : Space → Space) {s : ℝ} (hs : 0 < s) :
    AEStronglyMeasurable (actAt c n mu rb rc u s hs l F) volume := by
  have h : ∀ a b, Measurable fun x => (eta + s • F.h x) a b := fun a b => measurable_const.add ((hF.h_cont a b).measurable.const_mul s)
  have q : Measurable fun x => vent l x / (LCC11.root (eta + s • F.h x) * lapse (eta + s • F.h x)) := (vent_meas l).div ((me_root h).mul (me_lapse h))
  have m : Measurable fun x => s ^ 2 * aidS c.G s (F.h x) (still F.h x) (vent l x) := by
    unfold aidS
    exact (((me_vol h).mul (((measurable_const.mul (me_theta h (still_meas F.h))).mul q).sub (measurable_const.mul (q.pow_const 2)))).div_const _).const_mul _
  refine ((LCC8.actAt_meas c { n with lam := 0 } mu rb rc u hF hb hc hu hs).add m.aestronglyMeasurable).congr (ae_of_all _ fun x => ?_)
  rw [Pi.add_apply, actAt_aid]

lemma aid_meas (G : ℝ) (h : Space → Tab) (l : Space → Space) : Measurable (slowAid G h l) := by
  have t : Measurable fun x => Theta eta (still h x) := me_theta (g := fun _ => eta) (fun _ _ => measurable_const) (still_meas h)
  exact ((((measurable_const.mul t).mul (vent_meas l)).sub (measurable_const.mul ((vent_meas l).pow_const 2)))).div_const _

lemma aid_bound (G : ℝ) {B : ℝ} {F : Fields} (hs : ∀ x, (F.h x).IsSymm) {l : Space → Space} {x : Space} (g : Good B F x) (v : |vent l x| ≤ B) : |slowAid G F.h l x| ≤ 18 * B ^ 2 / |16 * Real.pi * G| := by
  have B0 : 0 ≤ B := (abs_nonneg _).trans v
  unfold slowAid
  rw [abs_div]
  refine div_le_div_of_nonneg_right ?_ (abs_nonneg _)
  rw [theta_eta (calm_still hs x)]
  have a := g.k 1 0 1
  have b := g.k 2 0 2
  have d := g.k 3 0 3
  have T : |-(still F.h x 1 0 1 + still F.h x 2 0 2 + still F.h x 3 0 3)| ≤ 3 * B := by
    rw [abs_neg]; exact (abs_add_three _ _ _).trans (by linarith)
  have p := mul_le_mul T v (abs_nonneg _) (by positivity)
  rw [← abs_mul] at p
  have q : |vent l x ^ 2| ≤ B ^ 2 := by rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) v 2
  calc _ ≤ |4 * -(still F.h x 1 0 1 + still F.h x 2 0 2 + still F.h x 3 0 3) * vent l x| + |6 * vent l x ^ 2| := abs_sub _ _
    _ = 4 * |-(still F.h x 1 0 1 + still F.h x 2 0 2 + still F.h x 3 0 3) * vent l x| + 6 * |vent l x ^ 2| := by
      rw [mul_assoc, abs_mul, abs_mul 6]; norm_num
    _ ≤ _ := by nlinarith
end

theorem e4 : E4 := by
  intro c n mu rb rc u hb hc hu F F' l l' hF hF' hl hl' R hR err herr
  obtain ⟨V, V0, hV⟩ := soft_bound hl
  obtain ⟨V', V0', hV'⟩ := soft_bound hl'
  obtain ⟨B, ⟨g, g', hB⟩, hBV, hBV'⟩ := (((good_eventually hF R).and ((good_eventually hF' R).and (eventually_ge_atTop (0 : ℝ)))).and ((eventually_ge_atTop V).and (eventually_ge_atTop V'))).exists
  have v := fun x => (hV x).trans hBV
  have v' := fun x => (hV' x).trans hBV'
  obtain ⟨C1, C1p, hC1⟩ := slow_bound c { n with lam := 0 } rb rc u hB
  set K := Metric.closedBall (0 : Space) R with hKdef
  have hK : IsCompact K := isCompact_closedBall _ _
  have mK : MeasurableSet K := hK.isClosed.measurableSet
  have la : ∀ {r : Space → ℝ}, LocallyIntegrable r → LocallyIntegrable fun x => |r x| := fun h => by simpa using loc_abs h 1
  have ibd : IntegrableOn (bd rb rc u) K := by
    have h1 : IntegrableOn (fun _ : Space => (1 : ℝ)) K := integrableOn_const hK.measure_lt_top.ne
    exact ((h1.add ((la hb).integrableOn_isCompact hK)).add ((la hc).integrableOn_isCompact hK)).add ((la hu).integrableOn_isCompact hK)
  have bd0 : ∀ x, 0 ≤ bd rb rc u x := fun x => by unfold bd; positivity
  have bd1 : ∀ x, 1 ≤ bd rb rc u x := fun x => by
    unfold bd; have h1 := abs_nonneg (rb x); have h2 := abs_nonneg (rc x); have h3 := abs_nonneg (rc x * u x); linarith
  have J0 : 0 ≤ ∫ x in K, bd rb rc u x := integral_nonneg bd0
  set C0 := c0 c { n with lam := 0 } B + 2 + |n.kap| with hC0
  have C0p : 0 ≤ C0 := by have := c.hG; rw [hC0]; unfold c0; positivity
  set J := ∫ x in K, bd rb rc u x
  let e := err / (2 * C0 * J + 1)
  have he : 0 < e := by positivity
  obtain ⟨del, d0, hdel⟩ := Metric.eventually_nhds_iff.1 (all_near c n mu rb rc u hB he)
  refine ⟨del, d0, fun s hs hsd => ?_⟩
  have near := hdel (y := s) (by rw [Real.dist_eq, sub_zero, abs_of_pos hs]; exact hsd) hs
  let d : Space → ℝ := fun x => actAt c n mu rb rc u s hs l' F' x - actAt c n mu rb rc u s hs l F x
  let q1 : Space → ℝ := fun x => slow c { n with lam := 0 } rb rc F' x - slow c { n with lam := 0 } rb rc F x
  let q2 : Space → ℝ := fun x => slowAid c.G F'.h l' x - slowAid c.G F.h l x
  let q : Space → ℝ := fun x => q1 x + q2 x
  have s2 : 0 < s ^ 2 := by positivity
  have out : ∀ x, x ∉ K → d x = 0 ∧ q1 x = 0 ∧ q2 x = 0 := fun x hx => by
    have hx' : R < ‖x‖ := by simpa [hKdef] using hx
    obtain ⟨o1, o2, o3, o4, o5, _⟩ := hR x hx'
    have op : ∀ᶠ z in 𝓝 x, R < ‖z‖ := (isOpen_lt continuous_const continuous_norm).mem_nhds hx'
    have k : still F'.h x = still F.h x := by
      funext c a b
      refine Fin.cases rfl (fun i => ?_) c
      have : (fun z => F'.h z a b) =ᶠ[𝓝 x] fun z => F.h z a b := op.mono fun z hz => by simp only [(hR z hz).1]
      rw [still_succ, still_succ, this.fderiv_eq]
    have gy : gradient F'.y x = gradient F.y x := by
      have : F'.y =ᶠ[𝓝 x] F.y := op.mono fun z hz => (hR z hz).2.1
      unfold gradient; rw [this.fderiv_eq]
    have w : vent l' x = vent l x := by
      unfold vent
      refine Finset.sum_congr rfl fun i _ => ?_
      have : (fun z => l' z i) =ᶠ[𝓝 x] fun z => l z i := op.mono fun z hz => by simp only [(hR z hz).2.2.2.2.2]
      rw [this.fderiv_eq]
    refine ⟨?_, ?_, ?_⟩
    · simp only [d, actAt_aid, LCC8.actAt_eq, relAt_eq, o1, o2, o3, o4, o5, k, gy, w, sub_self]
    · simp only [q1, slow, o1, o2, o3, o4, o5, k, gy, sub_self]
    · simp only [q2, slowAid, k, w, sub_self]
  have b1 : ∀ x ∈ K, |q1 x| ≤ 2 * C1 * bd rb rc u x := fun x hx => by
    refine (abs_sub _ _).trans ?_
    linarith [hC1 F' x (g' x hx), hC1 F x (g x hx)]
  have b2 : ∀ x ∈ K, |q2 x| ≤ 2 * (18 * B ^ 2 / |16 * Real.pi * c.G|) * bd rb rc u x := fun x hx => by
    refine (abs_sub _ _).trans ?_
    have a1 := aid_bound c.G hF'.symm (g' x hx) (v' x)
    have a2 := aid_bound c.G hF.symm (g x hx) (v x)
    have p : 0 ≤ 18 * B ^ 2 / |16 * Real.pi * c.G| := by positivity
    nlinarith [mul_le_mul_of_nonneg_left (bd1 x) p]
  have d1 : ∀ x ∈ K, |d x / s ^ 2 - q x| ≤ 2 * e * C0 * bd rb rc u x := fun x hx => by
    have h1 := near l' F' x (g' x hx) (v' x)
    have h2 := near l F x (g x hx) (v x)
    set z := cst c { n with lam := 0 } rb rc u s x + s ^ 2 * (n.kap * mu)
    have : d x / s ^ 2 - q x = ((actAt c n mu rb rc u s hs l' F' x - z - s ^ 2 * slowAll c n rb rc l' F' x) - (actAt c n mu rb rc u s hs l F x - z - s ^ 2 * slowAll c n rb rc l F x)) / s ^ 2 := by
      simp only [d, q, q1, q2, slowAll]; field_simp; ring
    rw [this, abs_div, abs_of_pos s2, div_le_iff₀ s2]
    refine (abs_sub _ _).trans ((add_le_add h1 h2).trans (le_of_eq (by ring)))
  have mq1 : AEStronglyMeasurable q1 volume := (slow_meas c { n with lam := 0 } rb rc hF' hb hc).sub (slow_meas c { n with lam := 0 } rb rc hF hb hc)
  have mq2 : AEStronglyMeasurable q2 volume := ((aid_meas c.G F'.h l').sub (aid_meas c.G F.h l)).aestronglyMeasurable
  have md : AEStronglyMeasurable d volume := (all_meas c n mu rb rc u hF' hb hc hu l' hs).sub (all_meas c n mu rb rc u hF hb hc hu l hs)
  have dom : ∀ {f : Space → ℝ} {A : ℝ}, AEStronglyMeasurable f volume → (∀ x ∈ K, |f x| ≤ A * bd rb rc u x) → (∀ x, x ∉ K → f x = 0) →
      Integrable f ∧ |∫ x, f x| ≤ A * J := fun {f A} mf h1 h2 => by
    have i1 : Integrable (K.indicator fun x => A * bd rb rc u x) := (integrable_indicator_iff mK).2 (ibd.const_mul A)
    have b1 : ∀ x, |f x| ≤ K.indicator (fun x => A * bd rb rc u x) x := fun x => by
      by_cases hx : x ∈ K
      · rw [indicator_of_mem hx]; exact h1 x hx
      · rw [indicator_of_notMem hx, h2 x hx, abs_zero]
    have i2 : Integrable f := i1.mono' mf (ae_of_all _ b1)
    refine ⟨i2, abs_integral_le_integral_abs.trans ((integral_mono i2.abs i1 b1).trans (le_of_eq ?_))⟩
    rw [integral_indicator mK, integral_const_mul]
  have iq1 := (dom mq1 b1 fun x hx => (out x hx).2.1).1
  have iq2 := (dom mq2 b2 fun x hx => (out x hx).2.2).1
  have iq : Integrable q := iq1.add iq2
  have r := dom (f := fun x => d x / s ^ 2 - q x) (A := 2 * e * C0) ((by simpa only [div_eq_mul_inv] using AEStronglyMeasurable.mul_const md (s ^ 2)⁻¹ : AEStronglyMeasurable (fun x => d x / s ^ 2) volume).sub (mq1.add mq2)) d1
    fun x hx => by simp only [q, (out x hx).1, (out x hx).2.1, (out x hx).2.2]; simp
  have id : Integrable fun x => d x / s ^ 2 := by
    have := r.1.add iq
    exact this.congr (ae_of_all _ fun x => by simp only [Pi.add_apply]; ring)
  have sp : ∫ x, q x = (∫ x, q1 x) + ∫ x, q2 x := integral_add iq1 iq2
  have fin : (∫ x, d x) / s ^ 2 - ((∫ x, q1 x) + ∫ x, q2 x) = ∫ x, (d x / s ^ 2 - q x) := by rw [← sp, integral_sub id iq, integral_div]
  change |(∫ x, d x) / s ^ 2 - ((∫ x, q1 x) + ∫ x, q2 x)| < err
  rw [fin]
  refine r.2.trans_lt ?_
  have : e * (2 * C0 * J + 1) = err := by simp only [e]; field_simp
  nlinarith

/-! ### rest in the slow limit -/
section rest
variable {c : Par} {n : LCC2.Num} {mu : ℝ} {rb rc u : Space → ℝ}

lemma Comes.unique {F F' : Fields} {l l' : Space → Space} {v v' : ℝ} (h : Comes c n mu rb rc u l F l' F' v) (h' : Comes c n mu rb rc u l F l' F' v') : v = v' := by
  by_contra ne
  have p : 0 < |v - v'| / 2 := by have := abs_pos.2 (sub_ne_zero.2 ne); linarith
  obtain ⟨d, d0, hd⟩ := h _ p
  obtain ⟨d', d0', hd'⟩ := h' _ p
  have m0 : 0 < min d d' / 2 := by have := lt_min d0 d0'; linarith
  have a := hd _ m0 (by linarith [min_le_left d d'])
  have b := hd' _ m0 (by linarith [min_le_right d d'])
  set z := (∫ x, (actAt c n mu rb rc u (min d d' / 2) m0 l' F' x - actAt c n mu rb rc u (min d d' / 2) m0 l F x)) / (min d d' / 2) ^ 2
  have : |v - v'| ≤ |z - v| + |z - v'| := by
    calc |v - v'| = |(z - v') - (z - v)| := by ring_nf
      _ ≤ |z - v'| + |z - v| := abs_sub _ _
      _ = _ := add_comm _ _
  linarith

/-- where the limit exists and is w, not to change to first order is a matter of w -/
lemma settles_iff {l : Space → Space} {F : Fields} {S : ℝ → Space → Space} {T : ℝ → Fields} {w : ℝ → ℝ} (h : ∀ t, Comes c n mu rb rc u l F (S t) (T t) (w t)) :
    Settles c n mu rb rc u l F S T ↔ HasDerivAt w 0 0 := by
  refine ⟨fun ⟨v, h1, h2⟩ => ?_, fun d => ⟨_, h, d⟩⟩
  have : v = w := funext fun t => (h1 t).unique (h t)
  rwa [this] at h2

variable {l : Space → Space} {h : Space → Tab} {y : Space → ℝ} {P : Space → Space}

section
variable (hs : ∀ x, (h x).IsSymm) (hl : ∀ a b, ∃ K, LipschitzWith K fun x => h x a b) (hc : Par.Class rb rc (fun x => pot (h x)) y P)
  (hu : LocallyIntegrable fun x => rc x * u x) (hS : Soft l)
include hs hl hc hu hS

lemma comes_metric {H : Space → Tab} (Hs : ∀ x, (H x).IsSymm) (HT : ∀ a b, Par.Test fun x => H x a b) (t : ℝ) :
    Comes c n mu rb rc u l ⟨h, y, P, id⟩ l ⟨fun x => h x + t • H x, y, P, id⟩ (slowChange c { n with lam := 0 } rb rc ⟨h, y, P, id⟩ ⟨fun x => h x + t • H x, y, P, id⟩ +
      ∫ x, (slowAid c.G (fun x => h x + t • H x) l x - slowAid c.G h l x)) := by
  choose R hR using fun a => fun b => LCC8.far_zero (HT a b).2
  obtain ⟨R0, hR0⟩ := (Set.finite_range fun p : Fin 4 × Fin 4 => R p.1 p.2).bddAbove
  refine e4 c n mu rb rc u hc.rb hc.rc hu ⟨h, y, P, id⟩ ⟨fun x => h x + t • H x, y, P, id⟩ l l ⟨hs, hl, hc.y, hc.P_meas, hc.P_bound, continuous_id⟩
    ⟨fun x => (hs x).add ((Hs x).smul t), fun a b => LCC8.lip_sum (hl a b) (LCC8.test_lip (HT a b)) t, hc.y, hc.P_meas, hc.P_bound, continuous_id⟩ hS hS R0 fun x hx => ⟨?_, rfl, rfl, rfl, rfl, rfl⟩
  have : H x = 0 := by ext a b; exact hR a b x ((hR0 ⟨(a, b), rfl⟩).trans_lt hx)
  simp only [this, smul_zero, add_zero]

lemma comes_same {y' : Space → ℝ} {P' X' : Space → Space} (F' : Fair ⟨h, y', P', X'⟩) {R : ℝ} (hR : ∀ x, R < ‖x‖ → y' x = y x ∧ P' x = P x ∧ X' x = x) :
    Comes c n mu rb rc u l ⟨h, y, P, id⟩ l ⟨h, y', P', X'⟩ (slowChange c { n with lam := 0 } rb rc ⟨h, y, P, id⟩ ⟨h, y', P', X'⟩) := by
  have := e4 c n mu rb rc u hc.rb hc.rc hu ⟨h, y, P, id⟩ ⟨h, y', P', X'⟩ l l ⟨hs, hl, hc.y, hc.P_meas, hc.P_bound, continuous_id⟩ F' hS hS R fun x hx => ⟨rfl, (hR x hx).1, (hR x hx).2.1, (hR x hx).2.2, rfl, rfl⟩
  simpa only [sub_self, integral_zero, add_zero] using this

lemma comes_potential {f : Space → ℝ} (hf : Par.Test f) (t : ℝ) :
    Comes c n mu rb rc u l ⟨h, y, P, id⟩ l ⟨h, fun x => y x + t * f x, P, id⟩ (slowChange c { n with lam := 0 } rb rc ⟨h, y, P, id⟩ ⟨h, fun x => y x + t * f x, P, id⟩) := by
  obtain ⟨R, hR⟩ := LCC8.far_zero hf.2
  exact comes_same hs hl hc hu hS ⟨hs, hl, LCC8.lip_sum hc.y (LCC8.test_lip hf) t, hc.P_meas, hc.P_bound, continuous_id⟩ (R := R) fun x hx => ⟨by simp only [hR x hx, mul_zero, add_zero], rfl, rfl⟩

lemma comes_flux {Q : Space → Space} (hQ : Par.Test Q) (t : ℝ) :
    Comes c n mu rb rc u l ⟨h, y, P, id⟩ l ⟨h, y, fun x => P x + t • Q x, id⟩ (slowChange c { n with lam := 0 } rb rc ⟨h, y, P, id⟩ ⟨h, y, fun x => P x + t • Q x, id⟩) := by
  obtain ⟨R, hR⟩ := LCC8.far_zero hQ.2
  obtain ⟨B, hB⟩ := hc.P_bound
  obtain ⟨C, hC⟩ := hQ.1.continuous.bounded_above_of_compact_support hQ.2
  refine comes_same hs hl hc hu hS ⟨hs, hl, hc.y, hc.P_meas.add (hQ.1.continuous.measurable.const_smul t), ⟨B + |t| * C, fun x => ?_⟩, continuous_id⟩ (R := R) fun x hx => ⟨rfl, by simp only [hR x hx, smul_zero, add_zero], rfl⟩
  refine (norm_add_le _ _).trans (add_le_add (hB x) ?_)
  rw [norm_smul, Real.norm_eq_abs]; exact mul_le_mul_of_nonneg_left (hC x) (abs_nonneg _)

lemma comes_place {v : Space → Space} (hv : Par.Test v) (t : ℝ) :
    Comes c n mu rb rc u l ⟨h, y, P, id⟩ l ⟨h, y, P, fun x => x + t • v x⟩ (slowChange c { n with lam := 0 } rb rc ⟨h, y, P, id⟩ ⟨h, y, P, fun x => x + t • v x⟩) := by
  obtain ⟨R, hR⟩ := LCC8.far_zero hv.2
  exact comes_same hs hl hc hu hS ⟨hs, hl, hc.y, hc.P_meas, hc.P_bound, continuous_id.add (hv.1.continuous.const_smul t)⟩ (R := R) fun x hx => ⟨rfl, rfl, by simp only [hR x hx, smul_zero, add_zero]⟩
end

/-- the same bending in all four directions leaves the slices' expansion as it is, so the helper's part does not feel it -/
lemma aid_blind (hs : ∀ x, (h x).IsSymm) (G : ℝ) (f : Space → ℝ) (l : Space → Space) (x : Space) : slowAid G (fun x => h x + (-2 * f x) • (1 : Tab)) l x = slowAid G h l x := by
  have s1 : ∀ x, (h x + (-2 * f x) • (1 : Tab)).IsSymm := fun x => (hs x).add (by unfold Matrix.IsSymm; simp)
  have k : ∀ (c i : Fin 3), still (fun x => h x + (-2 * f x) • (1 : Tab)) x c.succ 0 i.succ = still h x c.succ 0 i.succ := fun c i => by
    rw [still_succ, still_succ]; congr 2; funext z
    simp [Matrix.one_apply_ne (Fin.succ_ne_zero i).symm]
  unfold slowAid
  rw [theta_eta (calm_still s1 x), theta_eta (calm_still hs x)]
  have k1 := k 0 0
  have k2 := k 1 1
  have k3 := k 2 2
  simp only [show Fin.succ (0 : Fin 3) = (1 : Fin 4) from rfl, show Fin.succ (1 : Fin 3) = (2 : Fin 4) from rfl, show Fin.succ (2 : Fin 3) = (3 : Fin 4) from rfl] at k1 k2 k3
  rw [k1, k2, k3]

theorem e5 : E5 := by
  intro c kap mu rb rc u l h y P h1 hs hl hc hu hS s
  refine Par.t3 c rb rc _ y P h1 hc ⟨fun f hf => ?_, fun f hf => ?_, fun Q hQ => ?_, fun v hv => ?_⟩
  · have hH : ∀ a b, Par.Test fun x => ((-2 * f x) • (1 : Tab)) a b := fun a b => by
      refine ⟨?_, ?_⟩
      · simp only [Matrix.smul_apply, smul_eq_mul]; exact (contDiff_const.mul hf.1).mul contDiff_const
      · exact hf.2.comp_left (g := fun w => ((-2 * w) • (1 : Tab)) a b) (by simp)
    have Hs : ∀ x, ((-2 * f x) • (1 : Tab)).IsSymm := fun x => by unfold Matrix.IsSymm; simp
    have := (settles_iff (comes_metric hs hl hc hu hS Hs hH)).1 (s.vary_metric (fun x => (-2 * f x) • (1 : Tab)) Hs hH)
    convert this using 2 with t
    have e : (fun x => h x + t • (-2 * f x) • (1 : Tab)) = fun x => h x + (-2 * (t * f x)) • (1 : Tab) := by
      funext x; rw [smul_smul]; congr 2; ring
    have tf : Par.Test fun x => t * f x := ⟨contDiff_const.mul hf.1, hf.2.comp_left (g := fun w => t * w) (by simp)⟩
    have b : ∀ x, slowAid c.G (fun x => h x + (-2 * (t * f x)) • (1 : Tab)) l x = slowAid c.G h l x := aid_blind hs c.G (fun x => t * f x) l
    rw [e]
    simp only [b, sub_self, integral_zero, add_zero]
    rw [u5a c 0 kap 0 0 rb rc h y P hs hl _ tf]; simp
  · have := (settles_iff (comes_potential hs hl hc hu hS hf)).1 (s.vary_potential f hf); simp only [same_metric] at this; exact this
  · have := (settles_iff (comes_flux hs hl hc hu hS hQ)).1 (s.vary_flux Q hQ); simp only [same_metric] at this; exact this
  · have := (settles_iff (comes_place hs hl hc hu hS hv)).1 (s.vary_place v hv); simp only [same_metric] at this; exact this

lemma vent_zero (x : Space) : vent (fun _ => 0) x = 0 := by
  unfold vent; refine Finset.sum_eq_zero fun i _ => ?_
  have : (fun _ : Space => (0 : Space) i) = fun _ => 0 := rfl
  rw [this]; simp

lemma soft_zero : Soft fun _ => 0 := fun i => ⟨0, by
  have : (fun _ : Space => (0 : Space) i) = fun _ => 0 := rfl
  rw [this]; exact LipschitzWith.const 0⟩

lemma test_soft {V : Space → Space} (hV : Par.Test V) : Soft V := fun i => LCC8.test_lip ⟨(contDiff_piLp 2).1 hV.1 i, hV.2.comp_left (g := fun v : Space => v i) rfl⟩

theorem e6 : E6 := by
  have a : ∀ (c : Par) (kap mu : ℝ) (rb rc u phi y : Space → ℝ) (P : Space → Space), Par.Class rb rc phi y P → LocallyIntegrable (fun x => rc x * u x) → c.Stationary rb rc phi y P →
      AtRest c ⟨0, 0, 0, kap⟩ mu rb rc u (fun _ => 0) (fun x => (-2 * phi x) • (1 : Tab)) y P := fun c kap mu rb rc u phi y P hc hu s => by
    have e : (fun x => pot ((-2 * phi x) • (1 : Tab))) = phi := funext fun x => pot_unit _
    have hs : ∀ x, ((-2 * phi x) • (1 : Tab)).IsSymm := fun x => by unfold Matrix.IsSymm; simp
    have hl : ∀ a b, ∃ K, LipschitzWith K fun x => ((-2 * phi x) • (1 : Tab)) a b := fun a b => by
      obtain ⟨K, hK⟩ := hc.phi
      have e2 : (fun x => ((-2 * phi x) • (1 : Tab)) a b) = (fun w : ℝ => (-2 * (1 : Tab) a b) • w) ∘ phi := funext fun x => by
        simp only [Function.comp_apply, Matrix.smul_apply, smul_eq_mul]; ring
      rw [e2]; exact ⟨_, (lipschitzWith_smul _).comp hK⟩
    have hc' : Par.Class rb rc (fun x => pot ((-2 * phi x) • (1 : Tab))) y P := by rw [e]; exact hc
    have S := (u6 c 0 kap rb rc phi y P hc).1 s
    refine ⟨fun H Hs HT => (settles_iff (comes_metric hs hl hc' hu soft_zero Hs HT)).2 ?_, fun f hf => (settles_iff (comes_potential hs hl hc' hu soft_zero hf)).2 (S.vary_potential f hf),
      fun Q hQ => (settles_iff (comes_flux hs hl hc' hu soft_zero hQ)).2 (S.vary_flux Q hQ), fun v hv => (settles_iff (comes_place hs hl hc' hu soft_zero hv)).2 (S.vary_place v hv), fun V hV => ?_⟩
    · have z : ∀ (g : Space → Tab) (x : Space), slowAid c.G g (fun _ => 0) x = 0 := fun g x => by unfold slowAid; rw [vent_zero]; simp
      simp only [z, sub_self, integral_zero, add_zero]
      exact S.vary_metric H Hs HT
    · have sV := vent_supp hV
      obtain ⟨R, hR⟩ := LCC8.far_zero hV.2
      have F0 : Fair ⟨fun x => (-2 * phi x) • (1 : Tab), y, P, id⟩ := ⟨hs, hl, hc.y, hc.P_meas, hc.P_bound, continuous_id⟩
      have V1 := coord_cd (hV.1.of_le (show (1 : WithTop ℕ∞) ≤ ∞ by norm_cast))
      have st : ∀ t : ℝ, Soft fun x => (0 : Space) + t • V x := fun t => by
        have e : (fun x => (0 : Space) + t • V x) = fun x => t • V x := funext fun x => zero_add _
        rw [e]
        have c2 : ContDiff ℝ ∞ fun x => t • V x := hV.1.const_smul t
        have s2 : HasCompactSupport fun x => t • V x := hV.2.comp_left (g := fun v : Space => t • v) (smul_zero t)
        exact test_soft ⟨c2, s2⟩
      have w := fun t : ℝ => e4 c ⟨0, 0, 0, kap⟩ mu rb rc u hc.rb hc.rc hu ⟨fun x => (-2 * phi x) • (1 : Tab), y, P, id⟩ ⟨fun x => (-2 * phi x) • (1 : Tab), y, P, id⟩ (fun _ => 0) (fun x => 0 + t • V x) F0 F0
        soft_zero (st t) R fun x hx => ⟨rfl, rfl, rfl, rfl, rfl, by rw [hR x hx, smul_zero, add_zero]⟩
      refine (settles_iff w).2 ?_
      have v : ∀ (t : ℝ) x, slowAid c.G (fun x => (-2 * phi x) • (1 : Tab)) (fun x => 0 + t • V x) x - slowAid c.G (fun x => (-2 * phi x) • (1 : Tab)) (fun _ => 0) x = t ^ 2 * (-6 / (16 * Real.pi * c.G) * vent V x ^ 2) := fun t x => by
        have q : vent (fun x => (0 : Space) + t • V x) x = t * vent V x := by simp only [zero_add]; exact vent_smul t V x
        unfold slowAid
        rw [vent_zero, q, still_unit, theta_unit']; ring
      have z : slowChange c { (⟨0, 0, 0, kap⟩ : LCC2.Num) with lam := 0 } rb rc ⟨fun x => (-2 * phi x) • (1 : Tab), y, P, id⟩ ⟨fun x => (-2 * phi x) • (1 : Tab), y, P, id⟩ = 0 := by unfold slowChange; simp
      simp only [v, z, integral_const_mul]
      have := start 0 (-6 / (16 * Real.pi * c.G) * ∫ x, vent V x ^ 2)
      simpa using this
  refine ⟨a, fun c kap mu u g h1 h2 h3 => ?_⟩
  obtain ⟨rb, rc, phi, y, P, hc, s, _, _, p⟩ := t6 c g h1 h2 h3
  have e : (fun x => rc x * u) = u • rc := funext fun x => mul_comm _ _
  exact ⟨rb, rc, phi, y, P, hc, a c kap mu rb rc _ phi y P hc (by rw [e]; exact hc.rc.smul u) s, p⟩
end rest
end LCC12
