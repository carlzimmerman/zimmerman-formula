import drv1_a27_hole
import drv1_a27_motion

/-!
# DRV1 A27, rays: R0 to R6 and T4 of `drv1_a27_statement.lean`

The geodesic equation is y' = F y for y = (x, k), with F smooth off the centre. A solution with a null start towards the
clock's future stays null and towards the future (`whole_exists`), and is a `Motion`; the rest is `drv1_a27_motion.lean`.
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace DRV1.A27
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2 DRV1.A26
open Filter Set
open scoped Topology ContDiff

variable {M : ℝ}

/-- the geodesic equation as a first-order field on (place, tangent). -/
def FF (M : ℝ) (y : X × X) : X × X := (y.2, bend M y.1 y.2)
/-- everywhere but at the centre. -/
def UU : Set (X × X) := {y | 0 < rad y.1}

lemma UU_open : IsOpen UU := isOpen_lt continuous_const (continuous_rad.comp continuous_fst)

lemma FF_smooth (hM : 0 < M) : ∀ p ∈ UU, ContDiffAt ℝ 1 (FF M) p := by
  intro p hp
  have hg : ∀ a b c, ContDiffAt ℝ 1 (fun y : X × X => GamG (hole M) a b c y.1) p := fun a b c => by
    have h1 : ContDiffAt ℝ ∞ (GamG (hole M) a b c) p.1 :=
      (GamG_cd (cart_background (s := 1) (M := M) (Lam := 0)) a b c).contDiffAt (isOpen_cU.mem_nhds (mem_cU hM hp))
    have h2 : ContDiffAt ℝ 1 (GamG (hole M) a b c) p.1 := h1.of_le (by simp)
    exact h2.comp p contDiffAt_fst
  have hk : ∀ b : Fin 4, ContDiffAt ℝ 1 (fun y : X × X => y.2 b) p := fun b =>
    ((contDiff_apply ℝ ℝ b).comp contDiff_snd).contDiffAt
  refine contDiffAt_snd.prodMk (contDiffAt_pi.mpr fun a => ?_)
  unfold bend
  exact (ContDiffAt.sum fun b _ => ContDiffAt.sum fun c _ => ((hg a b c).mul (hk b)).mul (hk c)).neg

section sol
variable {J : Set ℝ} {y : ℝ → X × X}

lemma geo_of_sol (h : Sol (FF M) UU J y) {s : ℝ} (hs : s ∈ J) : Geo M (fun t => (y t).1) (fun t => (y t).2) s where
  off := (h s hs).1
  dx := (ContinuousLinearMap.fst ℝ X X).hasFDerivAt.comp_hasDerivAt s (h s hs).2
  dk := (ContinuousLinearMap.snd ℝ X X).hasFDerivAt.comp_hasDerivAt s (h s hs).2

lemma sol_of_ray {x k : ℝ → X} (h : Ray M J x k) : Sol (FF M) UU J (fun t => (x t, k t)) := fun s hs =>
  ⟨(h s hs).1.1, (h s hs).2.1.prodMk (h s hs).2.2⟩

lemma const_of (op : IsOpen J) (pc : IsPreconnected J) (h0 : (0:ℝ) ∈ J) {f : ℝ → ℝ}
    (hf : ∀ s ∈ J, HasDerivAt f 0 s) : ∀ s ∈ J, f s = f 0 := fun _ hs =>
  op.is_const_of_deriv_eq_zero pc (fun t ht => (hf t ht).differentiableAt.differentiableWithinAt)
    (fun t ht => (hf t ht).deriv) hs h0

/-- a solution whose start is an aim is an aim all along. -/
lemma aim_all (hM : 0 < M) (op : IsOpen J) (pc : IsPreconnected J) (h0 : (0:ℝ) ∈ J) (h : Sol (FF M) UU J y)
    (ha : Aim M (y 0).1 (y 0).2) : ∀ s ∈ J, Aim M (y s).1 (y s).2 := by
  have hg := fun s (hs : s ∈ J) => geo_of_sol h hs
  have hn : ∀ s ∈ J, square M (y s).1 (y s).2 = 0 := fun s hs =>
    (const_of op pc h0 (fun t ht => (hg t ht).dn hM) s hs).trans ha.2.1
  have hc : ContinuousOn (fun s => (y s).2 0) J := fun s hs => ((hg s hs).ki 0).continuousAt.continuousWithinAt
  have hal : ContinuousOn (fun s => al M (y s).1) J := fun s hs => ((hg s hs).da hM).continuousAt.continuousWithinAt
  have hne := no_zero pc.ordConnected h0 (f := fun s => (y s).2 0) (g := fun s => al M (y s).1 * |(y s).2 0|)
    (fun t ht => (hg t ht).ki 0) (hal.mul hc.abs) (fun t ht => by
      rw [bend_zero hM (h t ht).1]
      refine (bb_abs hM (h t ht).1 (hn t ht)).trans_eq ?_
      rw [mul_assoc, ← pow_two, sq_abs]) ha.2.2.ne'
  intro s hs
  refine ⟨(h s hs).1, hn s hs, ?_⟩
  by_contra hp
  obtain ⟨t, ht, e⟩ := pc.intermediate_value hs h0 hc ⟨not_lt.mp hp, ha.2.2.le⟩
  exact hne t ht e

lemma ray_of_sol (hM : 0 < M) (op : IsOpen J) (pc : IsPreconnected J) (h0 : (0:ℝ) ∈ J) (h : Sol (FF M) UU J y)
    (ha : Aim M (y 0).1 (y 0).2) : Ray M J (fun t => (y t).1) (fun t => (y t).2) := fun s hs =>
  ⟨aim_all hM op pc h0 h ha s hs, (geo_of_sol h hs).dx, (geo_of_sol h hs).dk⟩

end sol

/-- **R0**, with the solution it comes from. -/
theorem whole_exists (hM : 0 < M) {x0 k0 : X} (ha : Aim M x0 k0) :
    ∃ (J : Set ℝ) (y : ℝ → X × X), y 0 = (x0, k0) ∧ Max (FF M) UU J y ∧
      Whole M J (fun t => (y t).1) (fun t => (y t).2) x0 k0 := by
  obtain ⟨J, y, e, hm⟩ := max_exists UU_open (FF_smooth hM) (p := (x0, k0)) ha.1
  obtain ⟨op, pc, h0, hs, hmax⟩ := hm
  refine ⟨J, y, e, ⟨op, pc, h0, hs, hmax⟩, op, pc, h0, ray_of_sol hM op pc h0 hs (by rw [e]; exact ha), by simp [e],
    by simp [e], fun J' x' k' op' pc' h0' hr' ex ek => ?_⟩
  obtain ⟨sub, eq⟩ := hmax J' (fun t => (x' t, k' t)) op' pc' h0' (sol_of_ray hr') (by rw [e, ex, ek])
  exact ⟨sub, fun s hs => ⟨congrArg Prod.fst (eq hs), congrArg Prod.snd (eq hs)⟩⟩

theorem wholeRays : WholeRays := fun _ _ _ hM ha => by
  obtain ⟨J, y, -, -, h⟩ := whole_exists hM ha
  exact ⟨J, _, _, h⟩

/-- two whole rays with the same aim are the same ray. -/
lemma whole_unique {J J' : Set ℝ} {x k x' k' : ℝ → X} {x0 k0 : X} (h : Whole M J x k x0 k0) (h' : Whole M J' x' k' x0 k0) :
    J' = J ∧ ∀ s ∈ J, x' s = x s ∧ k' s = k s := by
  obtain ⟨op, pc, h0, hr, ex, ek, hm⟩ := h
  obtain ⟨op', pc', h0', hr', ex', ek', hm'⟩ := h'
  have a := hm J' x' k' op' pc' h0' hr' ex' ek'
  have b := hm' J x k op pc h0 hr ex ek
  exact ⟨subset_antisymm a.1 b.1, fun s hs => ⟨(b.2 s hs).1.symm, (b.2 s hs).2.symm⟩⟩

/-! ## the radius of a whole ray is a `Motion` -/

lemma root_le {z : ℝ} (hz : 0 ≤ z) : Real.sqrt z ≤ 1 + z := by
  rw [Real.sqrt_le_left (by linarith)]; nlinarith

lemma al_le (hM : 0 < M) {x : X} (hx : 0 < rad x) : al M x ≤ (1 + 2 * M / rad x) / rad x := by
  have e : al M x = Real.sqrt (2 * M / rad x) / rad x := by
    unfold al aR vS wS; rw [one_mul]; congr 2; ring
  rw [e]
  have := root_le (z := 2 * M / rad x) (by positivity)
  gcongr

/-- the compact set of places between two radii with bounded clock reading and bounded tangent. -/
def KK (r1 R : ℝ) : Set (X × X) :=
  (Icc (fun _ => -R) (fun _ => R) ∩ {x | r1 ≤ rad x}) ×ˢ Icc (fun _ => -R) (fun _ => R)

lemma KK_compact (r1 R : ℝ) : IsCompact (KK r1 R) :=
  (isCompact_Icc.inter_right (isClosed_le continuous_const continuous_rad)).prod isCompact_Icc

lemma KK_sub {r1 : ℝ} (h1 : 0 < r1) (R : ℝ) : KK r1 R ⊆ UU := fun _ hp => h1.trans_le hp.1.2

lemma comp_le_rad (x : X) (i : Fin 4) (hi : i ≠ 0) : |x i| ≤ rad x := by
  refine abs_le_of_sq_le_sq ?_ (Real.sqrt_nonneg _)
  rw [rad_sq]
  fin_cases i
  · exact absurd rfl hi
  · show x 1 ^ 2 ≤ _; nlinarith [sq_nonneg (x 2), sq_nonneg (x 3)]
  · show x 2 ^ 2 ≤ _; nlinarith [sq_nonneg (x 1), sq_nonneg (x 3)]
  · show x 3 ^ 2 ≤ _; nlinarith [sq_nonneg (x 1), sq_nonneg (x 2)]

/-- between two radii, with k^T and the clock's reading bounded, place and tangent stay in a compact set. -/
lemma mem_KK (hM : 0 < M) {x k : X} (ha : Aim M x k) {r1 r2 C D : ℝ} (h1 : 0 < r1) (hr1 : r1 ≤ rad x) (hr2 : rad x ≤ r2)
    (hC : k 0 ≤ C) (hD : |x 0| ≤ D) : (x, k) ∈ KK r1 (r2 + D + C * (2 + 2 * M / r1)) := by
  obtain ⟨hx, hn, h0⟩ := ha
  have hD0 : 0 ≤ D := (abs_nonneg _).trans hD
  have hC0 : 0 < C := h0.trans_le hC
  have hr20 : 0 < r2 := hx.trans_le hr2
  have hq : 0 ≤ 2 * M / r1 := by positivity
  have hb : ∀ i, |x i| ≤ r2 + D := fun i => by
    by_cases hi : i = 0
    · rw [hi]; linarith
    · linarith [comp_le_rad x i hi]
  have hv : al M x * rad x ≤ 1 + 2 * M / r1 := by
    have h2 := al_le hM hx
    have h3 : al M x * rad x ≤ 1 + 2 * M / rad x := by rwa [le_div_iff₀ hx] at h2
    have h4 : 2 * M / rad x ≤ 2 * M / r1 := by gcongr
    linarith
  have hk : ∀ i, |k i| ≤ C * (2 + 2 * M / r1) := fun i => by
    by_cases hi : i = 0
    · rw [hi, abs_of_pos h0]; nlinarith
    · have hp : |mom M x k i| ≤ k 0 := by
        refine abs_le_of_sq_le_sq ?_ h0.le
        rw [← null_pp hn]
        fin_cases i
        · exact absurd rfl hi
        · show mom M x k 1 ^ 2 ≤ _; nlinarith [sq_nonneg (mom M x k 2), sq_nonneg (mom M x k 3)]
        · show mom M x k 2 ^ 2 ≤ _; nlinarith [sq_nonneg (mom M x k 1), sq_nonneg (mom M x k 3)]
        · show mom M x k 3 ^ 2 ≤ _; nlinarith [sq_nonneg (mom M x k 1), sq_nonneg (mom M x k 2)]
      have e : k i = mom M x k i - al M x * x i * k 0 := by rw [mom_space i hi]; ring
      have ha := al_pos hM hx
      have h5 : |al M x * x i * k 0| ≤ (1 + 2 * M / r1) * k 0 := by
        rw [abs_mul, abs_mul, abs_of_pos ha, abs_of_pos h0]
        have := mul_le_mul_of_nonneg_left (comp_le_rad x i hi) ha.le
        exact mul_le_mul_of_nonneg_right (this.trans hv) h0.le
      rw [e]
      have h6 := abs_sub (mom M x k i) (al M x * x i * k 0)
      nlinarith
  have hCq : 0 ≤ C * (2 + 2 * M / r1) := by positivity
  refine ⟨⟨⟨fun i => ?_, fun i => ?_⟩, hr1⟩, ⟨fun i => ?_, fun i => ?_⟩⟩
  · have := (abs_le.mp (hb i)).1; show -(r2 + D + C * (2 + 2 * M / r1)) ≤ x i; linarith
  · have := (abs_le.mp (hb i)).2; show x i ≤ r2 + D + C * (2 + 2 * M / r1); linarith
  · have := (abs_le.mp (hk i)).1; show -(r2 + D + C * (2 + 2 * M / r1)) ≤ k i; linarith
  · have := (abs_le.mp (hk i)).2; show k i ≤ r2 + D + C * (2 + 2 * M / r1); linarith

/-- the radius of the solution, its rate and k^T, with the start's energy and angular momentum. -/
theorem motion_of (hM : 0 < M) {J : Set ℝ} {y : ℝ → X × X} (hm : Max (FF M) UU J y) (ha : Aim M (y 0).1 (y 0).2) :
    Motion M (energy M (y 0).1 (y 0).2) (jj M (y 0).1 (y 0).2) J (fun s => rad (y s).1) (fun s => rr (y s).1 (y s).2)
      (fun s => (y s).2 0) := by
  obtain ⟨op, pc, h0, hs, -⟩ := id hm
  have hg := fun s (hs' : s ∈ J) => geo_of_sol hs hs'
  have aim := aim_all hM op pc h0 hs ha
  have cE : ∀ s ∈ J, energy M (y s).1 (y s).2 = energy M (y 0).1 (y 0).2 :=
    const_of op pc h0 fun t ht => (hg t ht).dE hM
  have cJ : ∀ s ∈ J, jj M (y s).1 (y s).2 = jj M (y 0).1 (y 0).2 := fun s hs' => by
    have := fun i => const_of op pc h0 (fun t ht => (hg t ht).dJ hM i) s hs'
    unfold jj; rw [len_sq, len_sq, this 1, this 2, this 3]
  have clock : ∀ {a b C : ℝ}, a ∈ J → b ∈ J → a ≤ b → (∀ t ∈ Icc a b, (y t).2 0 ≤ C) →
      0 ≤ (y b).1 0 - (y a).1 0 ∧ (y b).1 0 - (y a).1 0 ≤ C * (b - a) := fun {a b C} ha' hb' hab hC => by
    have h1 := up pc.ordConnected (f := fun s => (y s).1 0) (fun t ht => (hg t ht).xi 0) ha' hb' hab hC
    have h2 := dn pc.ordConnected (f := fun s => (y s).1 0) (C := 0) (fun t ht => (hg t ht).xi 0) ha' hb' hab
      fun t ht => (aim t (pc.ordConnected.out ha' hb' ht)).2.2.le
    exact ⟨by linarith, h1⟩
  refine
    { hM := hM, hL := jj_nonneg, op := op, pc := pc, h0 := h0, pos := fun s h => (aim s h).1,
      dr := fun s h => (hg s h).dr, dw := fun s h => ?_, en := fun s h => ?_, dc := fun s h => ?_, cE := fun s h h3 => ?_,
      right := fun T hT sub r1 r2 C h1 hb => ?_, left := fun T hT sub r1 r2 C h1 hb => ?_ }
  · have := (hg s h).drr hM (aim s h).2.1
    rwa [cJ s h] at this
  · rw [← cE s h, ← cJ s h]; exact rr_sq hM (aim s h).1 (aim s h).2.1
  · refine ⟨_, (hg s h).ki 0, ?_⟩
    have hx := (aim s h).1
    rw [bend_zero hM hx, ← cJ s h]
    refine (bb_le hM hx (aim s h).2.1).trans ?_
    have hj := jj_nonneg (M := M) (x := (y s).1) (k := (y s).2)
    have ha' := al_le hM hx
    calc 3 / 2 * al M (y s).1 * jj M (y s).1 (y s).2 / rad (y s).1 ^ 2
        ≤ 3 / 2 * ((1 + 2 * M / rad (y s).1) / rad (y s).1) * jj M (y s).1 (y s).2 / rad (y s).1 ^ 2 := by gcongr
      _ = 3 / 2 * (1 + 2 * M / rad (y s).1) * jj M (y s).1 (y s).2 / rad (y s).1 ^ 3 := by field_simp
  · have hx := (aim s h).1
    have hk := k0_le hM hx (aim s h).2.1 (aim s h).2.2
    have h0' := (aim s h).2.2
    have hv : al M (y s).1 * rad (y s).1 ≤ 5 / 6 := by
      have hp : 0 ≤ al M (y s).1 * rad (y s).1 := mul_nonneg (al_pos hM hx).le hx.le
      have e : (al M (y s).1 * rad (y s).1) ^ 2 = 2 * M / rad (y s).1 := by
        rw [eq_div_iff hx.ne', ← al_sq hM hx]; ring
      have h4 : 2 * M / rad (y s).1 ≤ 2 / 3 := by rw [div_le_iff₀ hx]; linarith
      nlinarith
    rw [← cE s h]
    show (y s).2 0 ≤ _
    nlinarith
  · refine max_extend UU_open (FF_smooth hM) hm hT sub (KK_compact r1 (r2 + (|(y 0).1 0| + C * T) + C * (2 + 2 * M / r1)))
      (KK_sub h1 _) fun t ht => ?_
    have htJ := sub ht
    have hc := clock h0 htJ ht.1 fun u hu => (hb u ⟨hu.1, hu.2.trans_lt ht.2⟩).2.2
    have hC : 0 ≤ C := (aim 0 h0).2.2.le.trans (hb 0 ⟨le_rfl, hT⟩).2.2
    refine mem_KK hM (aim t htJ) h1 (hb t ht).1 (hb t ht).2.1 (hb t ht).2.2 (D := |(y 0).1 0| + C * T) ?_
    have h5 : C * (t - 0) ≤ C * T := by nlinarith [ht.2]
    rw [abs_le]
    constructor <;> linarith [neg_abs_le ((y 0).1 0), le_abs_self ((y 0).1 0), hc.1, hc.2, mul_nonneg hC hT.le]
  · refine max_extend_left UU_open (FF_smooth hM) hm hT sub (KK_compact r1 (r2 + (|(y 0).1 0| + C * T) + C * (2 + 2 * M / r1)))
      (KK_sub h1 _) fun t ht => ?_
    have htJ := sub ht
    have hc := clock htJ h0 ht.2 fun u hu => (hb u ⟨ht.1.trans_le hu.1, hu.2⟩).2.2
    have hC : 0 ≤ C := (aim 0 h0).2.2.le.trans (hb 0 ⟨by linarith, le_rfl⟩).2.2
    refine mem_KK hM (aim t htJ) h1 (hb t ht).1 (hb t ht).2.1 (hb t ht).2.2 (D := |(y 0).1 0| + C * T) ?_
    have h5 : C * (0 - t) ≤ C * T := by nlinarith [ht.1]
    rw [abs_le]
    constructor <;> linarith [neg_abs_le ((y 0).1 0), le_abs_self ((y 0).1 0), hc.1, hc.2, mul_nonneg hC hT.le]

/-! ## the start of a ray from afar -/

section start
variable {x k x0 k0 : X}

lemma inward_iff (hx : 0 < rad x) : Inward x k ↔ rr x k < 0 := by
  unfold Inward rr
  exact ⟨fun h => div_neg_of_neg_of_pos h hx, fun h => by
    by_contra hn
    exact absurd h (not_lt.mpr (div_nonneg (not_lt.mp hn) hx.le))⟩

lemma energy_pos (hM : 0 < M) (ha : Aim M x k) (h : 2 * M < rad x) : 0 < energy M x k := by
  have hx := ha.1
  have h1 := k0_le hM hx ha.2.1 ha.2.2
  have hv : al M x * rad x < 1 := by
    have hp : 0 ≤ al M x * rad x := mul_nonneg (al_pos hM hx).le hx.le
    have e : (al M x * rad x) ^ 2 = 2 * M / rad x := by
      rw [eq_div_iff hx.ne', ← al_sq hM hx]; ring
    have h4 : 2 * M / rad x < 1 := by rw [div_lt_one hx]; exact h
    nlinarith
  have := mul_pos ha.2.2 (sub_pos.mpr hv)
  linarith

lemma far_energy (hM : 0 < M) (h : FromAfar M x0 k0) : 0 < energy M x0 k0 :=
  energy_pos hM h.1 (by linarith [h.2.1])

lemma impact_sq (hE : 0 < energy M x k) : impact M x k ^ 2 * energy M x k ^ 2 = jj M x k := by
  unfold impact jj
  have := hE.ne'
  field_simp

lemma impact_nonneg (hE : 0 < energy M x k) : 0 ≤ impact M x k := div_nonneg (Real.sqrt_nonneg _) hE.le

lemma edge_sq (M : ℝ) : (3 * Real.sqrt 3 * M) ^ 2 = 27 * M ^ 2 := by
  have : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  rw [mul_pow, mul_pow, this]; ring

lemma below (hE : 0 < energy M x k) (h : impact M x k < 3 * Real.sqrt 3 * M) :
    jj M x k < 27 * M ^ 2 * energy M x k ^ 2 := by
  have h1 := pow_lt_pow_left₀ h (impact_nonneg hE) two_ne_zero
  rw [edge_sq] at h1
  rw [← impact_sq hE]
  exact mul_lt_mul_of_pos_right h1 (pow_pos hE 2)

lemma above_edge (hM : 0 < M) (hE : 0 < energy M x k) (h : 3 * Real.sqrt 3 * M < impact M x k) :
    27 * M ^ 2 * energy M x k ^ 2 < jj M x k := by
  have h1 := pow_lt_pow_left₀ h (by positivity) two_ne_zero
  rw [edge_sq] at h1
  rw [← impact_sq hE]
  exact mul_lt_mul_of_pos_right h1 (pow_pos hE 2)

lemma at_edge (hE : 0 < energy M x k) (h : impact M x k = 3 * Real.sqrt 3 * M) :
    jj M x k = 27 * M ^ 2 * energy M x k ^ 2 := by rw [← impact_sq hE, h, edge_sq]

/-- the whole ray with a given aim, its solution and its `Motion`, with the start put in. -/
lemma start (hM : 0 < M) (ha : Aim M x0 k0) : ∃ (J : Set ℝ) (y : ℝ → X × X), y 0 = (x0, k0) ∧
    Whole M J (fun t => (y t).1) (fun t => (y t).2) x0 k0 ∧
    Motion M (energy M x0 k0) (jj M x0 k0) J (fun s => rad (y s).1) (fun s => rr (y s).1 (y s).2) (fun s => (y s).2 0) := by
  obtain ⟨J, y, e, hm, hw⟩ := whole_exists hM ha
  have m := motion_of hM hm (by rw [e]; exact ha)
  rw [e] at m
  exact ⟨J, y, e, hw, m⟩

end start

/-! ## R1 to R6 -/

/-- **R1.** -/
theorem fallsIn : FallsIn := by
  intro M x0 k0 hM h hb
  obtain ⟨J, y, e, hw, m⟩ := start hM h.1
  have hE := far_energy hM h
  obtain ⟨S, -, hJ, anti, inf, zero⟩ := m.falls hE (below hE hb) (by show 3 * M < rad (y 0).1; rw [e]; exact h.2.1)
    (by show rr (y 0).1 (y 0).2 < 0; rw [e]; exact (inward_iff h.1.1).mp h.2.2)
  rw [hJ] at hw
  exact ⟨S, _, _, hw, anti, inf, zero⟩

/-- **R2.** -/
theorem turnsRound : TurnsRound := by
  intro M x0 k0 hM h hb
  obtain ⟨J, y, e, hw, m⟩ := start hM h.1
  have hE := far_energy hM h
  obtain ⟨hJ, s1, h1, h3, anti, mono, inf, inf'⟩ := m.turns hE (above_edge hM hE hb)
    (by show 3 * M < rad (y 0).1; rw [e]; exact h.2.1)
    (by show rr (y 0).1 (y 0).2 < 0; rw [e]; exact (inward_iff h.1.1).mp h.2.2)
  rw [hJ] at hw
  exact ⟨s1, _, _, hw, h1, h3, anti, mono, inf, inf'⟩

/-- **R3.** -/
theorem windsDown : WindsDown := by
  intro M x0 k0 hM h hb
  obtain ⟨J, y, e, hw, m⟩ := start hM h.1
  have hE := far_energy hM h
  obtain ⟨hJ, anti, out, inf, lim⟩ := m.winds hE (at_edge hE hb) (by show 3 * M < rad (y 0).1; rw [e]; exact h.2.1)
    (by show rr (y 0).1 (y 0).2 < 0; rw [e]; exact (inward_iff h.1.1).mp h.2.2)
  rw [hJ] at hw
  exact ⟨_, _, hw, anti, out, inf, lim⟩

/-- **R6.** -/
theorem closeIn : CloseIn := by
  intro M x0 k0 hM ha near inw
  obtain ⟨J, y, e, hw, m⟩ := start hM ha
  obtain ⟨S, hS, sub, anti, zero⟩ := m.close (by show rad (y 0).1 ≤ 3 * M; rw [e]; exact near)
    (by show rr (y 0).1 (y 0).2 < 0; rw [e]; exact (inward_iff ha.1).mp inw)
  exact ⟨J, S, _, _, hw, hS, sub, anti, zero⟩

/-- **R4.** -/
theorem exactlyIf : ExactlyIf := by
  intro M x0 k0 hM h
  constructor
  · rintro ⟨J, x, k, hw, s, -, hlt⟩
    by_contra hn
    rcases eq_or_lt_of_le (not_lt.mp hn) with e | l
    · obtain ⟨x', k', hw', -, out, -⟩ := windsDown M x0 k0 hM h e.symm
      have h1 := out s
      rw [← ((whole_unique hw' hw).2 s (mem_univ s)).1] at h1
      linarith
    · obtain ⟨s1, x', k', hw', -, hmin, anti, mono, -⟩ := turnsRound M x0 k0 hM h l
      have h1 : 3 * M < rad (x' s) := by
        rcases le_total s s1 with h1 | h1
        · exact hmin.trans_le (anti.antitoneOn (mem_Iic.mpr h1) (mem_Iic.mpr le_rfl) h1)
        · exact hmin.trans_le (mono.monotoneOn (mem_Ici.mpr le_rfl) (mem_Ici.mpr h1) h1)
      rw [← ((whole_unique hw' hw).2 s (mem_univ s)).1] at h1
      linarith
  · intro hb
    obtain ⟨S, x, k, hw, -, -, zero⟩ := fallsIn M x0 k0 hM h hb
    have h1 : ∀ᶠ s in 𝓝[<] S, rad (x s) < 2 * M := zero.eventually (gt_mem_nhds (by linarith))
    obtain ⟨s, hs, hlt⟩ := (h1.and self_mem_nhdsWithin).exists
    exact ⟨Iio S, x, k, hw, s, hlt, hs⟩

/-- every whole ray from afar has come from infinity. -/
lemma from_infinity (hM : 0 < M) {x0 k0 : X} (h : FromAfar M x0 k0) {J : Set ℝ} {x k : ℝ → X} (hw : Whole M J x k x0 k0) :
    Iic 0 ⊆ J ∧ Tendsto (fun s => rad (x s)) atBot atTop := by
  have key : ∀ (J' : Set ℝ) (x' k' : ℝ → X), Whole M J' x' k' x0 k0 → Iic 0 ⊆ J' →
      Tendsto (fun s => rad (x' s)) atBot atTop → Iic 0 ⊆ J ∧ Tendsto (fun s => rad (x s)) atBot atTop := by
    intro J' x' k' hw' sub inf
    obtain ⟨hJ, eq⟩ := whole_unique hw' hw
    refine ⟨hJ ▸ sub, inf.congr' ?_⟩
    filter_upwards [Iic_mem_atBot (0:ℝ)] with s hs
    rw [(eq s (sub hs)).1]
  rcases lt_trichotomy (impact M x0 k0) (3 * Real.sqrt 3 * M) with hb | hb | hb
  · obtain ⟨S, x', k', hw', -, inf, -⟩ := fallsIn M x0 k0 hM h hb
    have h0 : (0:ℝ) < S := hw'.2.2.1
    exact key _ x' k' hw' (fun s hs => lt_of_le_of_lt (mem_Iic.mp hs) h0) inf
  · obtain ⟨x', k', hw', -, -, inf, -⟩ := windsDown M x0 k0 hM h hb
    exact key _ x' k' hw' (subset_univ _) inf
  · obtain ⟨s1, x', k', hw', -, -, -, -, inf, -⟩ := turnsRound M x0 k0 hM h hb
    exact key _ x' k' hw' (subset_univ _) inf

/-- **R5.** -/
theorem impactMeaning : ImpactMeaning := by
  intro M x0 k0 hM h
  have hE := far_energy hM h
  refine ⟨hE, fun J x k hw => ?_⟩
  obtain ⟨sub, inf⟩ := from_infinity hM h hw
  obtain ⟨op, pc, h0, hr, ex, ek, -⟩ := hw
  have hg := fun s (hs : s ∈ J) => geo_of_sol (sol_of_ray hr) hs
  have cE : ∀ s ∈ J, energy M (x s) (k s) = energy M x0 k0 := fun s hs => by
    have := const_of op pc h0 (fun t ht => (hg t ht).dE hM) s hs
    simpa only [ex, ek] using this
  have cL : ∀ s ∈ J, len (cross (x s) (mom M (x s) (k s))) = len (cross x0 (mom M x0 k0)) := fun s hs => by
    have := fun i => const_of op pc h0 (fun t ht => (hg t ht).dJ hM i) s hs
    simp only [ex, ek] at this
    unfold len; rw [this 1, this 2, this 3]
  refine ⟨fun s hs => ⟨cE s hs, by unfold impact; rw [cE s hs, cL s hs]⟩, ?_⟩
  have lim : Tendsto (fun s => len (cross x0 (mom M x0 k0)) /
      Real.sqrt (energy M x0 k0 ^ 2 + 2 * M * jj M x0 k0 / rad (x s) ^ 3)) atBot (𝓝 (impact M x0 k0)) := by
    have h1 : Tendsto (fun s => 2 * M * jj M x0 k0 / rad (x s) ^ 3) atBot (𝓝 0) :=
      tendsto_const_nhds.div_atTop ((tendsto_pow_atTop three_ne_zero).comp inf)
    have h2 := (tendsto_const_nhds (x := energy M x0 k0 ^ 2) (f := atBot)).add h1
    rw [add_zero] at h2
    have h3 := h2.sqrt
    rw [Real.sqrt_sq hE.le] at h3
    exact tendsto_const_nhds.div h3 hE.ne'
  refine lim.congr' ?_
  filter_upwards [Iic_mem_atBot (0:ℝ)] with s hs
  have hsJ := sub hs
  have ha := (hr s hsJ).1
  have e1 : jj M (x s) (k s) = jj M x0 k0 := by unfold jj; rw [cL s hsJ]
  unfold miss
  rw [← cL s hsJ, cross_mom, ← cE s hsJ, ← e1, ← kk_eq hM ha.1 ha.2.1]
  rfl

/-! ## T4: the old clause on light is false -/

/-- M = 81, r = 200 (between 2M = 162 and 3M = 243), moving inward, impact parameter 3000/7 = 428.6 > 420.9. -/
theorem oldClause_false : ¬ OldClause := by
  intro h
  have hM : (0:ℝ) < 81 := by norm_num
  have r0 : rad ![0, 200, 0, 0] = 200 := by
    show Real.sqrt ((200:ℝ) ^ 2 + 0 ^ 2 + 0 ^ 2) = 200
    rw [show (200:ℝ) ^ 2 + 0 ^ 2 + 0 ^ 2 = 200 ^ 2 by norm_num]
    exact Real.sqrt_sq (by norm_num)
  have rp : 0 < rad ![0, 200, 0, 0] := by rw [r0]; norm_num
  have a0 : al 81 ![0, 200, 0, 0] = 9 / 2000 := by
    have h1 := al_sq hM rp
    rw [r0] at h1
    exact (sq_eq_sq₀ (al_pos hM rp).le (by norm_num)).mp (by linarith)
  have p1 : mom 81 ![0, 200, 0, 0] ![5, -1 / 2, 3, 0] 1 = 4 := by
    rw [mom_space 1 (by decide), a0]; show (-1 / 2 : ℝ) + 9 / 2000 * 200 * 5 = 4; norm_num
  have p2 : mom 81 ![0, 200, 0, 0] ![5, -1 / 2, 3, 0] 2 = 3 := by
    rw [mom_space 2 (by decide), a0]; show (3 : ℝ) + 9 / 2000 * 0 * 5 = 3; norm_num
  have p3 : mom 81 ![0, 200, 0, 0] ![5, -1 / 2, 3, 0] 3 = 0 := by
    rw [mom_space 3 (by decide), a0]; show (0 : ℝ) + 9 / 2000 * 0 * 5 = 0; norm_num
  have q : xp 81 ![0, 200, 0, 0] ![5, -1 / 2, 3, 0] = 800 := by
    unfold xp; rw [p1, p2, p3]; show (200:ℝ) * 4 + 0 * 3 + 0 * 0 = 800; norm_num
  have en : energy 81 ![0, 200, 0, 0] ![5, -1 / 2, 3, 0] = 7 / 5 := by
    rw [energy_eq, q, a0]; show (5:ℝ) - 9 / 2000 * 800 = 7 / 5; norm_num
  have ang : jj 81 ![0, 200, 0, 0] ![5, -1 / 2, 3, 0] = 360000 := by rw [jj_eq, p1, p2, p3, q, r0]; norm_num
  have aim : Aim 81 ![0, 200, 0, 0] ![5, -1 / 2, 3, 0] :=
    ⟨rp, by rw [square_eq, p1, p2, p3]; show -(5:ℝ) ^ 2 + (4 ^ 2 + 3 ^ 2 + 0 ^ 2) = 0; norm_num,
      by show (0:ℝ) < 5; norm_num⟩
  have inw : Inward ![0, 200, 0, 0] ![5, -1 / 2, 3, 0] := by
    show (200:ℝ) * (-1 / 2) + 0 * 3 + 0 * 0 < 0; norm_num
  obtain ⟨J, S, x, k, hw, hS, sub, -, zero⟩ := closeIn 81 _ _ hM aim (by rw [r0]; norm_num) inw
  have h1 : ∀ᶠ s in 𝓝[<] S, rad (x s) < 2 * 81 := zero.eventually (gt_mem_nhds (by norm_num))
  obtain ⟨s, hlt, hs⟩ := (h1.and (Ioo_mem_nhdsLT hS)).exists
  have hb := (h 81 _ _ hM aim (by rw [r0]; norm_num) inw).mp ⟨J, x, k, hw, s, sub ⟨hs.1.le, hs.2⟩, hs.1, hlt⟩
  have h2 := below (by rw [en]; norm_num) hb
  rw [ang, en] at h2
  norm_num at h2

end DRV1.A27
end
