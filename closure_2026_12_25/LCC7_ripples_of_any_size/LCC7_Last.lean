import LCC7_Rise
/-! S4, S5, S6: no ripple comes back; one with the quantity above zero ends; one that lasts dies out. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC7
open LCC1

lemma stays {f : ℝ → ℝ} {t0 t1 : ℝ} (d : ∀ t ∈ Icc t0 t1, HasDerivAt f 0 t) : ∀ t ∈ Icc t0 t1, f t = f t0 :=
  constant_of_has_deriv_right_zero (fun t h => (d t h).continuousAt.continuousWithinAt) fun t h => (d t (Ico_subset_Icc_self h)).hasDerivWithinAt

/-- a period read backwards -/
lemma mirrored {g : ℝ → ℝ} {L : ℝ} (p : Function.Periodic g L) (a : ℝ) : ∫ z in (0 : ℝ)..L, g (a - z) = ∫ z in (0 : ℝ)..L, g z := by
  rw [intervalIntegral.integral_comp_sub_left g a, sub_zero]
  have := p.intervalIntegral_add_eq (a - L) 0
  rwa [sub_add_cancel, zero_add] at this

section
variable {c : Par} {lam : ℝ} {b : Space} {J : Set ℝ} {F : Plane} {L : ℝ}

lemma mean_same {f : ℝ → ℝ} {v : ℝ} (hL : 0 < L) (h : ∀ z, f z = v) : mean L f = v := by
  unfold mean; simp only [h, intervalIntegral.integral_const, sub_zero, smul_eq_mul]; field_simp

/-- if the quantity stands still for a while, everything is even and stays as it is -/
lemma still_of_flat (hJ : IsOpen J) (hl : 0 < lam) (hR : Ripple b J F) (hO : Obeys c lam b J F) (hP : Ring L J F) {t0 t1 : ℝ} (h01 : t0 < t1) (hI : Icc t0 t1 ⊆ J)
    (flat : ∀ t ∈ Icc t0 t1, lift L F t = lift L F t0) : ∀ t ∈ Icc t0 t1, ∀ z, dt F.T t z = dt F.T t 0 ∧ dz F.y t z = dz F.y t0 0 ∧ theta F t z = theta F t0 0 := by
  have hL := hP.pos
  have f := fine hJ hR.toSmooth
  have k0 : 0 < lam / (8 * Real.pi * c.G) := by have := c.hG; have := Real.pi_pos; positivity
  have cth' : ContinuousOn (Function.uncurry (dz (theta F))) (J ×ˢ univ) := (dz_cd hJ f.th (m := 0) (by simp)).continuousOn
  have R := fun t ht => s3 c lam b J F L hJ hl.le hR hO hP t (hI ht)
  have ms : ∀ t ∈ Icc t0 t1, mean L (dz F.y t) = mean L (dz F.y t0) := stays fun t ht => (R t ht).2.2.2.1
  have mt : ∀ t ∈ Icc t0 t1, mean L (theta F t) = mean L (theta F t0) := stays fun t ht => (R t ht).2.2.2.2
  -- inside, theta is even
  have ev : ∀ t ∈ Ioo t0 t1, ∀ z, theta F t z = theta F t 0 := fun t ht => by
    have hJt := hI (Ioo_subset_Icc_self ht)
    have d0 : HasDerivAt (lift L F) 0 t := by
      refine (hasDerivAt_const t (lift L F t0)).congr_of_eventuallyEq ?_
      filter_upwards [Ioo_mem_nhds ht.1 ht.2] with u hu using flat u (Ioo_subset_Icc_self hu)
    obtain ⟨d1, b0, s0, -, -⟩ := R t (Ioo_subset_Icc_self ht)
    have sum := d1.unique d0
    have sh : shear c lam L F t = 0 := by linarith
    have cP2 : Continuous fun z => (F.P t z) 2 := by have := cont_z hR.P hJt; fun_prop
    have r0 : ∀ z, 0 < dt F.T t z / (F.P t z) 2 := fun z => div_pos (hR.runs t hJt z) (flux_up hR hO hJt z)
    have cg : Continuous fun z => dt F.T t z / (F.P t z) 2 * dz (theta F) t z ^ 2 :=
      ((cont_z f.N.continuousOn hJt).div cP2 fun z => (flux_up hR hO hJt z).ne').mul ((cont_z cth' hJt).pow 2)
    have i0 : ∫ z in (0 : ℝ)..L, dt F.T t z / (F.P t z) 2 * dz (theta F) t z ^ 2 = 0 := by
      unfold shear at sh; exact (mul_eq_zero.1 sh).resolve_left k0.ne'
    have on : ∀ z ∈ Icc 0 L, dz (theta F) t z = 0 := by
      by_contra no
      push Not at no
      obtain ⟨z, hz, hz'⟩ := no
      have := intervalIntegral.integral_pos hL cg.continuousOn (fun z _ => mul_nonneg (r0 z).le (sq_nonneg _)) ⟨z, hz, mul_pos (r0 z) (by positivity)⟩
      linarith
    have per : Function.Periodic (dz (theta F) t) L := per_z (hP.spread t hJt)
    have all : ∀ z, dz (theta F) t z = 0 := fun z => by
      obtain ⟨y, hy, e⟩ := per.exists_mem_Ico₀ hL z
      rw [e]; exact on y (Ico_subset_Icc_self hy)
    have dd : Differentiable ℝ (theta F t) := fun z => (has_dz' ((at_pt hJ f.th hJt z).differentiableAt (by simp))).differentiableAt
    exact fun z => is_const_of_deriv_eq_zero dd all z 0
  -- so the clock's rate is even
  have evN : ∀ t ∈ Ioo t0 t1, ∀ z, dt F.T t z = dt F.T t 0 := fun t ht => by
    have hJt := hI (Ioo_subset_Icc_self ht)
    have bend : ∀ z, dz (dz (dt F.T)) t z = dt (theta F) t 0 := fun z => by
      rw [← theta_rate hJ hR.toSmooth hJt z]
      unfold dt
      refine Filter.EventuallyEq.deriv_eq ?_
      filter_upwards [Ioo_mem_nhds ht.1 ht.2] with u hu using ev u hu z
    have f1 : ContDiffOn ℝ 1 (Function.uncurry (dz (dt F.T))) (J ×ˢ univ) := dz_cd hJ f.N (by norm_num)
    have hd : ∀ z, HasDerivAt (dz (dt F.T) t) (dt (theta F) t 0) z := fun z => by rw [← bend z]; exact has_dz' ((at_pt hJ f1 hJt z).differentiableAt (by simp))
    have lin : ∀ (h : ℝ → ℝ) (k : ℝ), (∀ z, HasDerivAt h k z) → h L = h 0 → k = 0 := fun h k dh e => by
      have := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := L) (fun z _ => dh z) intervalIntegrable_const
      rw [e, sub_self, intervalIntegral.integral_const, sub_zero, smul_eq_mul] at this
      exact (mul_eq_zero.1 this).resolve_left hL.ne'
    have PN := hP.rate t hJt
    have PN' : ∀ z, dz (dt F.T) t (z + L) = dz (dt F.T) t z := per_z PN
    have g0 := lin _ _ hd (by have := PN' 0; rwa [zero_add] at this)
    have cN : ∀ z, dz (dt F.T) t z = dz (dt F.T) t 0 := fun z =>
      is_const_of_deriv_eq_zero (fun z => (hd z).differentiableAt) (fun z => by rw [(hd z).deriv, g0]) z 0
    have hd' : ∀ z, HasDerivAt (dt F.T t) (dz (dt F.T) t 0) z := fun z => by rw [← cN z]; exact has_dz' ((at_pt hJ f.N hJt z).differentiableAt (by simp))
    have g1 := lin _ _ hd' (by have := PN 0; rwa [zero_add] at this)
    exact fun z => is_const_of_deriv_eq_zero (fun z => (hd' z).differentiableAt) (fun z => by rw [(hd' z).deriv, g1]) z 0
  have evs : ∀ t ∈ Ioo t0 t1, ∀ z, dz F.y t z = dz F.y t 0 := fun t ht z => by
    have hJt := hI (Ioo_subset_Icc_self ht)
    have q := hO.flux t hJt z 0
    rw [evN t ht z] at q
    have := mul_left_cancel₀ (hR.runs t hJt 0).ne' q
    rw [flux_is hR hO hJt, flux_is hR hO hJt] at this
    exact (rule_along c b).up.injOn (hR.pulls t hJt z) (hR.pulls t hJt 0) this
  -- and up to the ends of the time
  have line : ∀ {g : ℝ → ℝ → ℝ}, ContinuousOn (Function.uncurry g) (J ×ˢ univ) → ∀ z, ContinuousOn (fun t => g t z) (Icc t0 t1) := fun hg z =>
    hg.comp (f := fun t => (t, z)) (by fun_prop) fun t ht => ⟨hI ht, mem_univ z⟩
  have close : ∀ {g h : ℝ → ℝ}, ContinuousOn g (Icc t0 t1) → ContinuousOn h (Icc t0 t1) → (∀ t ∈ Ioo t0 t1, g t = h t) → ∀ t ∈ Icc t0 t1, g t = h t := fun hg hh e =>
    EqOn.of_subset_closure e hg hh Ioo_subset_Icc_self (by rw [closure_Ioo h01.ne])
  have s1 : ∀ t ∈ Icc t0 t1, ∀ z, dz F.y t z = mean L (dz F.y t0) := fun t ht z => by
    refine close (line f.s z) continuousOn_const (fun u hu => ?_) t ht
    rw [← ms u (Ioo_subset_Icc_self hu), mean_same hL (evs u hu)]; exact evs u hu z
  have s2 : ∀ t ∈ Icc t0 t1, ∀ z, theta F t z = mean L (theta F t0) := fun t ht z => by
    refine close (line f.th.continuousOn z) continuousOn_const (fun u hu => ?_) t ht
    rw [← mt u (Ioo_subset_Icc_self hu), mean_same hL (ev u hu)]; exact ev u hu z
  have l := left_mem_Icc.2 h01.le
  exact fun t ht z => ⟨close (line f.N.continuousOn z) (line f.N.continuousOn 0) (fun u hu => evN u hu z) t ht, by rw [s1 t ht z, s1 t0 l 0], by rw [s2 t ht z, s2 t0 l 0]⟩

lemma lift_mono (hJ : IsOpen J) (hl : 0 < lam) (hR : Ripple b J F) (hO : Obeys c lam b J F) (hP : Ring L J F) {t0 t1 : ℝ} (hI : Icc t0 t1 ⊆ J) : MonotoneOn (lift L F) (Icc t0 t1) := by
  have R := fun t ht => s3 c lam b J F L hJ hl.le hR hO hP t (hI ht)
  refine monotoneOn_of_deriv_nonneg (convex_Icc _ _) (fun t h => (R t h).1.continuousAt.continuousWithinAt) (fun t h => (R t (interior_subset h)).1.differentiableAt.differentiableWithinAt) fun t h => ?_
  obtain ⟨d, p, q, -⟩ := R t (interior_subset h)
  rw [d.deriv]; linarith

theorem s4 : S4 := by
  intro c lam b J F L t0 t1 a hJ hl hR hO hP h01 hI back
  have l := left_mem_Icc.2 h01.le
  have r := right_mem_Icc.2 h01.le
  have ps : Function.Periodic (dz F.y t0) L := hP.slope t0 (hI l)
  have pt : Function.Periodic (theta F t0) L := hP.spread t0 (hI l)
  have pp : Function.Periodic (fun z => (theta F t0 z - mean L (theta F t0)) * (dz F.y t0 z - mean L (dz F.y t0))) L := fun z => by simp only [ps z, pt z]
  have same : lift L F t1 = lift L F t0 := by
    rcases back with h | h
    · have e1 : mean L (dz F.y t1) = mean L (dz F.y t0) := by unfold mean; simp only [(h _).1]; rw [turned ps]
      have e2 : mean L (theta F t1) = mean L (theta F t0) := by unfold mean; simp only [(h _).2]; rw [turned pt]
      unfold lift; rw [e1, e2]; simp only [(h _).1, (h _).2]; exact turned pp a
    · have e1 : mean L (dz F.y t1) = mean L (dz F.y t0) := by unfold mean; simp only [(h _).1]; rw [mirrored ps]
      have e2 : mean L (theta F t1) = mean L (theta F t0) := by unfold mean; simp only [(h _).2]; rw [mirrored pt]
      unfold lift; rw [e1, e2]; simp only [(h _).1, (h _).2]; exact mirrored pp a
  have m := lift_mono hJ hl hR hO hP hI
  exact still_of_flat hJ hl hR hO hP h01 hI fun t ht => le_antisymm (same ▸ m ht r ht.2) (m l ht ht.1)

/-- the quantity squared is at most `reach` times its own rate -/
lemma squeeze (hJ : IsOpen J) (hl : 0 < lam) (hR : Ripple b J F) (hO : Obeys c lam b J F) (hP : Ring L J F) {Q S t : ℝ} (ht : t ∈ J)
    (ev : ∀ z, dt F.T t z * (F.P t z) 2 = Q) (st : ∀ z, ‖grade b F t z‖ ≤ S) :
    0 < reach c lam L (mean L (dz F.y t)) Q S ∧ lift L F t ^ 2 / reach c lam L (mean L (dz F.y t)) Q S ≤ bow L F t + shear c lam L F t := by
  have hL := hP.pos
  have f := fine hJ hR.toSmooth
  have hG := c.hG
  have pi := Real.pi_pos
  have cs := cont_z f.s ht
  have cth := cont_z f.th.continuousOn ht
  have cth' : Continuous (dz (theta F) t) := cont_z (dz_cd hJ f.th (m := 0) (by simp)).continuousOn ht
  have hQ : 0 < Q := by rw [← ev 0]; exact mul_pos (hR.runs t ht 0) (flux_up hR hO ht 0)
  have S0 : 0 ≤ S := (norm_nonneg _).trans (st 0)
  have hB := most_pos c S0
  set B := most c S with hBd
  set m := mean L (dz F.y t) with hm
  set mt := mean L (theta F t) with hmt
  have mL : L * m = ∫ z in (0 : ℝ)..L, dz F.y t z := mean_mul hL _
  have m0 : 0 < m := by
    have := intervalIntegral.integral_pos hL cs.continuousOn (fun z _ => (hR.pulls t ht z).le) ⟨0, left_mem_Icc.2 hL.le, hR.pulls t ht 0⟩
    rw [← mL] at this; exact pos_of_mul_pos_right this hL.le
  -- the flux is at most B
  have P2 : ∀ z, (F.P t z) 2 ≤ B := fun z => by
    have n0 : c.w (F.P t z) ≠ 0 := fun e => by
      have h1 := hO.push t ht z
      have h2 := add_up_coord hR.across (dz F.y t z)
      unfold grade at h1; rw [h1, e] at h2
      have := hR.pulls t ht z; simp at h2; linarith
    calc (F.P t z) 2 ≤ ‖F.P t z‖ := (le_abs_self _).trans (by simpa using PiLp.norm_apply_le (F.P t z) 2)
      _ = most c ‖c.w (F.P t z)‖ := norm_flux c n0
      _ ≤ B := by rw [← hO.push t ht z]; exact most_mono c (norm_nonneg _) (st z)
  set V := ∫ z in (0 : ℝ)..L, |dz (theta F) t z| with hV
  have V0 : 0 ≤ V := intervalIntegral.integral_nonneg hL.le fun z _ => abs_nonneg _
  -- theta stays within V of its mean
  have dev : ∀ z ∈ Icc 0 L, |theta F t z - mt| ≤ V := fun z hz => by
    have two : ∀ u ∈ Icc 0 L, |theta F t z - theta F t u| ≤ V := fun u hu => by
      rw [← intervalIntegral.integral_eq_sub_of_hasDerivAt (a := u) (b := z) (fun x _ => has_dz' ((at_pt hJ f.th ht x).differentiableAt (by simp))) (cth'.intervalIntegrable _ _)]
      have h1 := intervalIntegral.norm_integral_le_integral_norm_uIoc (f := dz (theta F) t) (a := u) (b := z) (μ := volume)
      refine h1.trans ?_
      rw [hV, intervalIntegral.integral_of_le hL.le]
      refine setIntegral_mono_set (cth'.abs.integrableOn_Ioc) (ae_of_all _ fun _ => abs_nonneg _) (HasSubset.Subset.eventuallyLE ?_)
      exact Ioc_subset_Ioc (le_min hu.1 hz.1) (max_le hu.2 hz.2)
    have e : L * (theta F t z - mt) = ∫ u in (0 : ℝ)..L, (theta F t z - theta F t u) := by
      rw [isub (f := fun _ => theta F t z) (g := theta F t) continuous_const cth, ← mean_mul hL (theta F t), intervalIntegral.integral_const]
      simp only [sub_zero, smul_eq_mul]; ring
    have h := intervalIntegral.norm_integral_le_of_norm_le_const (a := 0) (b := L) (f := fun u => theta F t z - theta F t u) (C := V) fun u hu => two u (Ioc_subset_Icc_self (by rwa [uIoc_of_le hL.le] at hu))
    rw [← e, Real.norm_eq_abs, abs_mul, abs_of_pos hL, sub_zero, abs_of_pos hL, mul_comm] at h
    exact le_of_mul_le_mul_right h hL
  have w2 : ∫ z in (0 : ℝ)..L, |dz F.y t z - m| ≤ 2 * m * L := by
    have : ∫ z in (0 : ℝ)..L, (dz F.y t z + m) = 2 * m * L := by
      rw [iadd (f := dz F.y t) (g := fun _ => m) cs continuous_const, ← mL, intervalIntegral.integral_const]; simp only [sub_zero, smul_eq_mul]; ring
    rw [← this]
    refine intervalIntegral.integral_mono_on hL.le ((cs.sub continuous_const).abs.intervalIntegrable _ _) ((cs.add continuous_const).intervalIntegrable _ _) fun z _ => ?_
    have := hR.pulls t ht z
    rw [abs_le]; constructor <;> linarith
  have L1 : |lift L F t| ≤ V * (2 * m * L) := by
    unfold lift
    rw [← hm, ← hmt]
    refine (intervalIntegral.abs_integral_le_integral_abs hL.le).trans ?_
    refine le_trans ?_ (mul_le_mul_of_nonneg_left w2 V0)
    rw [← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_mono_on hL.le (((cth.sub continuous_const).mul (cs.sub continuous_const)).abs.intervalIntegrable _ _) ((continuous_const.mul (cs.sub continuous_const).abs).intervalIntegrable _ _) fun z hz => ?_
    rw [abs_mul]; exact mul_le_mul_of_nonneg_right (dev z hz) (abs_nonneg _)
  set E := ∫ z in (0 : ℝ)..L, dz (theta F) t z ^ 2 with hE
  have V2 : V ^ 2 ≤ L * E := by
    have := sq_int_le cth'.abs hL
    simpa only [sq_abs] using this
  have E0 : 0 ≤ E := intervalIntegral.integral_nonneg hL.le fun z _ => sq_nonneg _
  have L2 : lift L F t ^ 2 ≤ 4 * m ^ 2 * L ^ 3 * E := by
    calc lift L F t ^ 2 = |lift L F t| ^ 2 := (sq_abs _).symm
      _ ≤ (V * (2 * m * L)) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) L1 2
      _ = V ^ 2 * (4 * m ^ 2 * L ^ 2) := by ring
      _ ≤ L * E * (4 * m ^ 2 * L ^ 2) := mul_le_mul_of_nonneg_right V2 (by positivity)
      _ = _ := by ring
  have sh : lam / (8 * Real.pi * c.G) * (Q / B ^ 2 * E) ≤ shear c lam L F t := by
    unfold shear
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    rw [hE, ← intervalIntegral.integral_const_mul]
    have cP2 : Continuous fun z => (F.P t z) 2 := by have := cont_z hR.P ht; fun_prop
    refine intervalIntegral.integral_mono_on hL.le ((continuous_const.mul (cth'.pow 2)).intervalIntegrable _ _)
      ((((cont_z f.N.continuousOn ht).div cP2 fun z => (flux_up hR hO ht z).ne').mul (cth'.pow 2)).intervalIntegrable _ _) fun z _ => ?_
    refine mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
    have p := flux_up hR hO ht z
    rw [div_le_div_iff₀ (by positivity) p, ← ev z]
    have : (F.P t z) 2 ^ 2 ≤ B ^ 2 := pow_le_pow_left₀ p.le (P2 z) 2
    nlinarith [mul_le_mul_of_nonneg_left this (hR.runs t ht z).le]
  have C0 : 0 < reach c lam L m Q S := by unfold reach; rw [← hBd]; positivity
  refine ⟨C0, ?_⟩
  obtain ⟨-, b0, -⟩ := s3 c lam b J F L hJ hl.le hR hO hP t ht
  refine le_trans ?_ (sh.trans (by linarith))
  rw [div_le_iff₀ C0]
  refine L2.trans (le_of_eq ?_)
  unfold reach; rw [← hBd]; field_simp; ring

/-- both ways out of S5 and S6 in one -/
lemma ends (hJ : IsOpen J) (hl : 0 < lam) (hR : Ripple b J F) (hO : Obeys c lam b J F) (hP : Ring L J F) {Q S t0 t1 : ℝ} (h01 : t0 ≤ t1) (hI : Icc t0 t1 ⊆ J) (hW : Within b F Q S (Icc t0 t1)) :
    0 < reach c lam L (mean L (dz F.y t0)) Q S ∧ mean L (dz F.y t1) = mean L (dz F.y t0) ∧
    (0 < lift L F t0 → t1 - t0 < reach c lam L (mean L (dz F.y t0)) Q S / lift L F t0) ∧ (lift L F t1 < 0 → t1 - t0 < reach c lam L (mean L (dz F.y t0)) Q S / -lift L F t1) := by
  have R := fun t ht => s3 c lam b J F L hJ hl.le hR hO hP t (hI ht)
  have ms := stays fun t ht => (R t ht).2.2.2.1
  have sq := fun t ht => squeeze hJ hl hR hO hP (hI ht) (hW.even t ht) (hW.steep t ht)
  have C0 := (sq t0 (left_mem_Icc.2 h01)).1
  exact ⟨C0, ms t1 (right_mem_Icc.2 h01), ends_soon C0 h01 (fun t ht => (R t ht).1) fun t ht => by rw [← ms t ht]; exact (sq t ht).2⟩

theorem s5 : S5 := fun _ _ _ _ _ _ _ _ _ _ hJ hl hR hO hP h01 hI hW h => (ends hJ hl hR hO hP h01 hI hW).2.2.1 h

lemma never_up (hJ : IsOpen J) (hl : 0 < lam) (hR : Ripple b J F) (hO : Obeys c lam b J F) (hP : Ring L J F) {Q S t0 : ℝ} (hI : Ici t0 ⊆ J) (hW : Within b F Q S (Ici t0)) : lift L F t0 ≤ 0 := by
  by_contra h
  have h := not_le.1 h
  have sub : ∀ t1, Icc t0 t1 ⊆ Ici t0 := fun t1 t ht => ht.1
  have C0 := (ends hJ hl hR hO hP le_rfl ((sub _).trans hI) ⟨fun t ht => hW.even t (sub _ ht), fun t ht => hW.steep t (sub _ ht)⟩).1
  set C := reach c lam L (mean L (dz F.y t0)) Q S with hC
  have p : 0 < C / lift L F t0 := div_pos C0 h
  have := (ends hJ hl hR hO hP (t1 := t0 + C / lift L F t0) (by linarith) ((sub _).trans hI) ⟨fun t ht => hW.even t (sub _ ht), fun t ht => hW.steep t (sub _ ht)⟩).2.2.1 h
  rw [← hC, add_sub_cancel_left] at this
  exact lt_irrefl _ this

theorem s6 : S6 := by
  constructor
  · intro c lam b J F L Q S t0 hJ hl hR hO hP hI hW t ht
    have up : ∀ u, t0 ≤ u → lift L F u ≤ 0 := fun u hu =>
      never_up hJ hl hR hO hP ((Ici_subset_Ici.2 hu).trans hI) ⟨fun t h => hW.even t (hu.trans h), fun t h => hW.steep t (hu.trans h)⟩
    have sub : ∀ t1, Icc t0 t1 ⊆ Ici t0 := fun t1 t ht => ht.1
    obtain ⟨C0, -, -, dn⟩ := ends hJ hl hR hO hP ht.le ((sub _).trans hI) ⟨fun t ht => hW.even t (sub _ ht), fun t ht => hW.steep t (sub _ ht)⟩
    set C := reach c lam L (mean L (dz F.y t0)) Q S
    have d0 : 0 < t - t0 := sub_pos.2 ht
    have low : -(C / (t - t0)) ≤ lift L F t := by
      rcases (up t ht.le).eq_or_lt with h | h
      · rw [h]; exact neg_nonpos.2 (div_pos C0 d0).le
      · have h' := dn h
        have n : 0 < -lift L F t := neg_pos.2 h
        rw [lt_div_iff₀ n] at h'
        have : -lift L F t < C / (t - t0) := by rw [lt_div_iff₀ d0]; linarith
        linarith
    refine ⟨up t ht.le, low, fun t' h' => ?_⟩
    have R := fun u (hu : u ∈ Icc t t') => s3 c lam b J F L hJ hl.le hR hO hP u (hI (ht.le.trans hu.1))
    have f := fine hJ hR.toSmooth
    have cN'' : ContinuousOn (Function.uncurry (dz (dz (dt F.T)))) (J ×ˢ univ) := (dz_cd hJ (dz_cd hJ f.N (m := 1) (by norm_num)) (m := 0) (by simp)).continuousOn
    have cth' : ContinuousOn (Function.uncurry (dz (theta F))) (J ×ˢ univ) := (dz_cd hJ f.th (m := 0) (by simp)).continuousOn
    have cP2 : ContinuousOn (fun p : ℝ × ℝ => (F.P p.1 p.2) 2) (J ×ˢ univ) := by have := hR.P; unfold Function.uncurry at this; fun_prop
    have c2 : ContinuousOn (fun p : ℝ × ℝ => dz (theta F) p.1 p.2 ^ 2) (J ×ˢ univ) := cth'.pow 2
    have c1 : ContinuousOn (fun p : ℝ × ℝ => dt F.T p.1 p.2 / (F.P p.1 p.2) 2) (J ×ˢ univ) := f.N.continuousOn.div cP2 fun p hp => (flux_up hR hO hp.1 p.2).ne'
    have cc : ContinuousOn (fun p : ℝ × ℝ => dt F.T p.1 p.2 / (F.P p.1 p.2) 2 * dz (theta F) p.1 p.2 ^ 2) (J ×ˢ univ) := c1.mul c2
    have cont : ContinuousOn (fun u => bow L F u + shear c lam L F u) (Icc t t') := fun u hu => by
      have hu' := hI (ht.le.trans hu.1)
      refine ContinuousAt.continuousWithinAt (ContinuousAt.add ?_ (continuousAt_const.mul ?_))
      · exact ring_cont (g := fun t z => dz (dz (dt F.T)) t z * dz F.y t z) hJ (cN''.mul f.s) hu' 0 L
      · exact ring_cont (g := fun t z => dt F.T t z / (F.P t z) 2 * dz (theta F) t z ^ 2) hJ cc hu' 0 L
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (f := lift L F) (fun u hu => (R u (by rwa [uIcc_of_le h'] at hu)).1) (by rw [intervalIntegrable_iff_integrableOn_Icc_of_le h']; exact cont.integrableOn_Icc)]
    linarith [up t' (ht.le.trans h')]
  · intro c lam b F L Q S hl hR hO hP hW
    have w : ∀ I : Set ℝ, Within b F Q S I := fun I => ⟨fun t _ => hW.even t (mem_univ _), fun t _ => hW.steep t (mem_univ _)⟩
    have zero : ∀ t, lift L F t = 0 := fun t => by
      refine le_antisymm (never_up isOpen_univ hl hR hO hP (subset_univ _) (w _)) (not_lt.1 fun h => ?_)
      have C0 := (ends isOpen_univ hl hR hO hP (le_refl t) (subset_univ _) (w _)).1
      set C := reach c lam L (mean L (dz F.y t)) Q S with hC
      have n : 0 < C / -lift L F t := div_pos C0 (neg_pos.2 h)
      obtain ⟨-, m, -, dn⟩ := ends isOpen_univ hl hR hO hP (t0 := t - C / -lift L F t) (t1 := t) (by linarith) (subset_univ _) (w _)
      have := dn h
      rw [← m, ← hC] at this; simp at this
    have rest : ∀ t z, dz F.y t z = dz F.y 0 0 ∧ theta F t z = theta F 0 0 := fun t z => by
      have h01 : min t 0 - 1 < max t 0 + 1 := by linarith [min_le_left t 0, le_max_left t 0]
      have S := still_of_flat isOpen_univ hl hR hO hP h01 (subset_univ _) fun u _ => by rw [zero, zero]
      have a := S t ⟨by linarith [min_le_left t 0], by linarith [le_max_left t 0]⟩ z
      have b := S 0 ⟨by linarith [min_le_right t 0], by linarith [le_max_right t 0]⟩ 0
      exact ⟨a.2.1.trans b.2.1.symm, a.2.2.trans b.2.2.symm⟩
    intro t z
    refine ⟨?_, rest t z⟩
    have e := (hW.even t (mem_univ _) z).trans (hW.even 0 (mem_univ _) 0).symm
    rw [flux_is hR hO (mem_univ t), flux_is hR hO (mem_univ 0), (rest t z).1] at e
    exact mul_right_cancel₀ ((rule_along c b).pos _ (hR.pulls 0 (mem_univ _) 0)).ne' e

end
end LCC7
