import Mathlib
/-! # GAP: a galaxy inside de Sitter space selects no value of a0/(c^2 sqrt Lambda). Units c = G = 1; `a` is a0, `L` is Lambda, `x = |pull on the clock|/a`.
The field equations themselves are premises here (derived by machine in `gap_derive.py`). Proved:
1. `shape_unique`: clock at rest, matter on circular orbits: for every a > 0 and every lapse slope `Ap >= 0` the metric function is fixed, in (0,1], by one equation with exactly one root.
2. `never_degenerates`: the coefficient that would have to vanish for the held equation to break down is negative for every a > 0.
3. `outside_speed`, `outside_ok`, `horizon_crossed`, `nariai`: outside the balance radius Schwarzschild-de Sitter with a freely falling clock fits, for every mass with 9 L M^2 < 1; a does not appear.
4. `held_horizon_rough`, `gr_horizon_smooth`, `no_held_hole`: a clock at rest out to the cosmological horizon has an unbounded slope of the metric there for every a > 0, and none for a = 0; at a black hole's horizon it cannot be held at all.
5. `weak_field`: the weak-field galaxy exists for every a, L, M. `slide`, `no_weak_selection`: a change of a is the same as a change of the mass, so nothing true for all masses can select a.
6. `no_selection`: 1 and 3 together, for every kappa > 0. -/
open Real Filter Topology Set
namespace GAP

noncomputable def w (x : ℝ) : ℝ := log (1 + x) - x / (1 + x)

theorem w_zero : w 0 = 0 := by simp [w]

theorem w_alt {x : ℝ} (h : 0 ≤ x) : w x = log (1 + x) - 1 + 1 / (1 + x) := by
  unfold w; have : 1 + x ≠ 0 := by positivity
  field_simp; ring

theorem w_mono {x y : ℝ} (hx : 0 ≤ x) (h : x ≤ y) : w x ≤ w y := by
  have hy : 0 ≤ y := hx.trans h
  have p : 0 < 1 + x := by linarith
  have q : 0 < 1 + y := by linarith
  have k := one_sub_inv_le_log_of_pos (div_pos q p)
  rw [log_div q.ne' p.ne', inv_div] at k
  rw [w_alt hx, w_alt hy]
  have e : 1 / (1 + x) - 1 / (1 + y) ≤ 1 - (1 + x) / (1 + y) := by
    rw [div_sub_div _ _ p.ne' q.ne', one_sub_div q.ne', div_le_div_iff₀ (by positivity) q]
    nlinarith [mul_nonneg (sub_nonneg.2 h) hx, mul_pos p q, mul_nonneg (mul_nonneg (sub_nonneg.2 h) hx) q.le]
  linarith

theorem w_nonneg {x : ℝ} (h : 0 ≤ x) : 0 ≤ w x := by simpa [w_zero] using w_mono le_rfl h

theorem w_top : Tendsto w atTop atTop := by
  have h : Tendsto (fun x : ℝ => log (1 + x) - 1) atTop atTop :=
    tendsto_atTop_add_const_right _ _ (tendsto_log_atTop.comp (tendsto_atTop_add_const_left _ _ tendsto_id))
  refine tendsto_atTop_mono' _ ?_ h
  filter_upwards [eventually_ge_atTop (0:ℝ)] with x hx
  rw [w_alt hx]; have : 0 ≤ 1 / (1 + x) := by positivity
  linarith

theorem w_cont : ContinuousOn w (Ici 0) := by
  intro x hx; have : (1 + x) ≠ 0 := by have := mem_Ici.1 hx; positivity
  unfold w; exact ContinuousAt.continuousWithinAt (by fun_prop (disch := assumption))

/-- 1. the held metric function `y = sqrt F` exists and is unique for every a > 0 -/
theorem shape_unique {a L r Ap : ℝ} (ha : 0 < a) (hL : 0 ≤ L) (hr : 0 < r) (hA : 0 ≤ Ap) (h : L * r ^ 2 < 1) :
    ∃! y, (0 < y ∧ y ≤ 1) ∧ y ^ 2 * (1 + 2 * r * Ap) = 1 - L * r ^ 2 - 2 * a ^ 2 * r ^ 2 * w (Ap * y / a) := by
  set H : ℝ → ℝ := fun y => y ^ 2 * (1 + 2 * r * Ap) + 2 * a ^ 2 * r ^ 2 * w (Ap * y / a) with hH
  have mono : ∀ y z, 0 ≤ y → y < z → H y < H z := by
    intro y z hy hz
    have h1 : w (Ap * y / a) ≤ w (Ap * z / a) := w_mono (by positivity) (by gcongr)
    have h2 : y ^ 2 < z ^ 2 := by nlinarith
    have h3 : 0 < 1 + 2 * r * Ap := by positivity
    have h4 := mul_lt_mul_of_pos_right h2 h3
    have h5 := mul_le_mul_of_nonneg_left h1 (by positivity : 0 ≤ 2 * a ^ 2 * r ^ 2)
    simp only [hH]; linarith
  have cont : ContinuousOn H (Icc 0 1) := by
    refine ContinuousOn.add (by fun_prop) (ContinuousOn.mul continuousOn_const (w_cont.comp (by fun_prop) ?_))
    intro y hy; have := hy.1; exact mem_Ici.2 (by positivity)
  have h0 : H 0 ≤ 1 - L * r ^ 2 := by simp [hH, w_zero]; linarith
  have h1 : 1 - L * r ^ 2 ≤ H 1 := by
    have := w_nonneg (x := Ap * 1 / a) (by positivity)
    have k : 0 ≤ 2 * a ^ 2 * r ^ 2 * w (Ap * 1 / a) := by positivity
    have k2 : 0 ≤ 2 * r * Ap := by positivity
    have k3 : 0 ≤ L * r ^ 2 := by positivity
    simp only [hH]; linarith
  obtain ⟨y, hy, e⟩ := intermediate_value_Icc (zero_le_one) cont ⟨h0, h1⟩
  have pos : 0 < y := by
    rcases hy.1.lt_or_eq with p | p
    · exact p
    · exfalso; rw [← p] at e; simp [hH, w_zero] at e; linarith
  refine ⟨y, ⟨⟨pos, hy.2⟩, by simp only [hH] at e; linarith⟩, ?_⟩
  rintro z ⟨⟨zp, -⟩, ez⟩
  have ez' : H z = H y := by rw [e]; simp only [hH]; linarith
  rcases lt_trichotomy z y with q | q | q
  · exact absurd ez' (mono z y zp.le q).ne
  · exact q
  · exact absurd ez' (mono y z pos.le q).ne'

/-- 2. eliminating y' from the constraint and the flux equation leaves this coefficient of x' -/
theorem never_degenerates {a r x y : ℝ} (ha : 0 < a) (hr : 0 < r) (hx : 0 < x) (hy : 0 < y) :
    (2 * y - 2 * r * (a * x)) * (r * a / (1 + x) ^ 2) - 2 * r * a * y + 2 * a ^ 2 * r ^ 2 * (x / (1 + x) ^ 2)
      = -(2 * r * a * y * (2 * x + x ^ 2) / (1 + x) ^ 2) ∧ -(2 * r * a * y * (2 * x + x ^ 2) / (1 + x) ^ 2) < 0 := by
  constructor
  · field_simp; ring
  · rw [neg_lt_zero]; positivity

/-- Schwarzschild-de Sitter -/
noncomputable def f (M L r : ℝ) : ℝ := 1 - 2 * M / r - L * r ^ 2 / 3

/-- 3. a clock released from rest at the balance radius: its speed squared -/
theorem outside_speed {L r r0 : ℝ} (hr : 0 < r) : (1 - L * r0 ^ 2) - f (L * r0 ^ 3 / 3) L r = L * (r - r0) ^ 2 * (r + 2 * r0) / (3 * r) := by
  unfold f; field_simp; ring

theorem outside_ok {L r r0 : ℝ} (hL : 0 < L) (hr : 0 < r) (h0 : 0 < r0) : 0 ≤ (1 - L * r0 ^ 2) - f (L * r0 ^ 3 / 3) L r := by
  rw [outside_speed hr]; positivity

theorem balance {L r0 : ℝ} (h0 : 0 < r0) : f (L * r0 ^ 3 / 3) L r0 = 1 - L * r0 ^ 2 := by
  have := outside_speed (L := L) (r0 := r0) h0; simp at this; linarith

/-- the clock is still moving, at finite speed, where the horizon is -/
theorem horizon_crossed {L r r0 : ℝ} (h : L * r0 ^ 2 < 1) (hf : f (L * r0 ^ 3 / 3) L r = 0) : 0 < (1 - L * r0 ^ 2) - f (L * r0 ^ 3 / 3) L r := by
  rw [hf]; linarith

/-- every mass below the largest one has its balance radius, inside the horizon -/
theorem nariai {L M : ℝ} (hL : 0 < L) (hM : 0 < M) (h : 9 * L * M ^ 2 < 1) : ∃ r0, 0 < r0 ∧ M = L * r0 ^ 3 / 3 ∧ L * r0 ^ 2 < 1 := by
  have p : 0 < 3 * M / L := by positivity
  refine ⟨(3 * M / L) ^ ((1:ℝ) / 3), by positivity, ?_, ?_⟩
  · have : ((3 * M / L) ^ ((1:ℝ) / 3)) ^ 3 = 3 * M / L := by
      rw [← rpow_natCast, ← rpow_mul p.le]; norm_num
    rw [this]; field_simp
  · set q := (3 * M / L) ^ ((1:ℝ) / 3) with hq
    have e : q ^ 3 = 3 * M / L := by rw [hq, ← rpow_natCast, ← rpow_mul p.le]; norm_num
    have c : (L * q ^ 2) ^ 3 = 9 * L * M ^ 2 := by
      have : (L * q ^ 2) ^ 3 = L ^ 3 * (q ^ 3) ^ 2 := by ring
      rw [this, e]; field_simp; ring
    by_contra k; push_neg at k
    have := one_le_pow₀ (n := 3) k
    rw [c] at this; linarith

/-- 4. a clock at rest near the cosmological horizon, with the law: |sigma| sqrt F, hence the slope of the metric, has no bound -/
theorem held_horizon_rough {ι : Type*} {l : Filter ι} {a L rh : ℝ} (ha : 0 < a) (hrh : 0 < rh) {r s y : ι → ℝ}
    (hr : Tendsto r l (𝓝 rh)) (hs : Tendsto s l atTop)
    (eq : ∀ i, y i ^ 2 - 2 * r i * s i * y i = 1 - L * r i ^ 2 - 2 * a ^ 2 * r i ^ 2 * w (s i / a)) : Tendsto (fun i => s i * y i) l atTop := by
  have W : Tendsto (fun i => w (s i / a)) l atTop := w_top.comp (hs.atTop_div_const ha)
  have c1 : Tendsto (fun i => a ^ 2 * r i) l (𝓝 (a ^ 2 * rh)) := hr.const_mul _
  have c2 : Tendsto (fun i => (L * r i ^ 2 - 1) / (2 * r i)) l (𝓝 ((L * rh ^ 2 - 1) / (2 * rh))) :=
    (((hr.pow 2).const_mul L).sub_const 1).div (hr.const_mul 2) (by positivity)
  have T := c2.add_atTop (c1.pos_mul_atTop (by positivity) W)
  refine tendsto_atTop_mono' _ ?_ T
  filter_upwards [hr.eventually (lt_mem_nhds hrh)] with i hi
  have e := eq i
  have : (L * r i ^ 2 - 1) / (2 * r i) + a ^ 2 * r i * w (s i / a) = (L * r i ^ 2 - 1 + 2 * a ^ 2 * r i ^ 2 * w (s i / a)) / (2 * r i) := by
    field_simp
  rw [this, div_le_iff₀ (by positivity)]; nlinarith [sq_nonneg (y i)]

/-- with a = 0 (no law) the same product has a finite limit -/
theorem gr_horizon_smooth {ι : Type*} {l : Filter ι} {L rh : ℝ} (hrh : 0 < rh) {r s y : ι → ℝ}
    (hr : Tendsto r l (𝓝 rh)) (hy : Tendsto y l (𝓝 0)) (hp : ∀ i, 0 < r i) (eq : ∀ i, y i ^ 2 - 2 * r i * s i * y i = 1 - L * r i ^ 2) :
    Tendsto (fun i => s i * y i) l (𝓝 ((0 ^ 2 - 1 + L * rh ^ 2) / (2 * rh))) := by
  have T : Tendsto (fun i => (y i ^ 2 - 1 + L * r i ^ 2) / (2 * r i)) l (𝓝 ((0 ^ 2 - 1 + L * rh ^ 2) / (2 * rh))) :=
    (((hy.pow 2).sub_const 1).add ((hr.pow 2).const_mul L)).div (hr.const_mul 2) (by positivity)
  refine T.congr fun i => ?_
  have := hp i; have e := eq i
  rw [div_eq_iff (by positivity)]; linarith

/-- a clock held where the pull is inward and without bound (a black hole's horizon) is impossible for every a > 0 -/
theorem no_held_hole {ι : Type*} {l : Filter ι} [l.NeBot] {a L rh : ℝ} (ha : 0 < a) (hL : 0 ≤ L) (hrh : 0 < rh) {r s y : ι → ℝ}
    (hr : Tendsto r l (𝓝 rh)) (hs : Tendsto s l atTop) (hy : ∀ i, 0 ≤ y i)
    (eq : ∀ i, y i ^ 2 + 2 * r i * s i * y i = 1 - L * r i ^ 2 - 2 * a ^ 2 * r i ^ 2 * w (s i / a)) : False := by
  have W : Tendsto (fun i => w (s i / a)) l atTop := w_top.comp (hs.atTop_div_const ha)
  have c : Tendsto (fun i => 2 * a ^ 2 * r i ^ 2) l (𝓝 (2 * a ^ 2 * rh ^ 2)) := (hr.pow 2).const_mul _
  have T := c.pos_mul_atTop (by positivity) W
  obtain ⟨i, h1, h2, h3⟩ := ((T.eventually_gt_atTop 1).and ((hr.eventually (lt_mem_nhds hrh)).and (hs.eventually_gt_atTop 0))).exists
  have := hy i; have e := eq i
  have k1 : 0 ≤ 2 * r i * s i * y i := by positivity
  have k2 : 0 ≤ L * r i ^ 2 := by positivity
  nlinarith [sq_nonneg (y i)]

/-- 5. the weak-field galaxy. `N` is Newton's pull with the repulsion `q r` (q = L/3); the law acts where the clock is held -/
noncomputable def N (M q r : ℝ) : ℝ := M / r ^ 2 - q * r
noncomputable def law (a s : ℝ) : ℝ := (s + sqrt (s ^ 2 + 4 * a * s)) / 2

theorem law_eq {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s) : 0 ≤ law a s ∧ law a s ^ 2 = s * (a + law a s) := by
  have h := sq_sqrt (by positivity : 0 ≤ s ^ 2 + 4 * a * s)
  unfold law; exact ⟨by positivity, by nlinarith⟩

theorem weak_field {a q M : ℝ} (ha : 0 < a) (hq : 0 < q) (hM : 0 < M) : ∃ (r0 : ℝ) (g : ℝ → ℝ), 0 < r0 ∧ ContinuousOn g (Ioi 0) ∧
    (∀ r, 0 < r → r ≤ r0 → 0 ≤ g r ∧ g r ^ 2 = N M q r * (a + g r)) ∧ (∀ r, r0 ≤ r → g r = N M q r) ∧
    (∀ r, 0 < r → 0 ≤ (-M / r0 - q * r0 ^ 2 / 2) - (-M / r - q * r ^ 2 / 2)) := by
  have p : 0 < M / q := by positivity
  set r0 := (M / q) ^ ((1:ℝ) / 3) with h0
  have hp : 0 < r0 := by positivity
  have e : r0 ^ 3 = M / q := by rw [h0, ← rpow_natCast, ← rpow_mul p.le]; norm_num
  have eM : M = q * r0 ^ 3 := by rw [e]; field_simp
  have z : N M q r0 = 0 := by unfold N; rw [eM]; field_simp; ring
  have pos : ∀ r, 0 < r → r ≤ r0 → 0 ≤ N M q r := by
    intro r hr h
    have : N M q r = q * (r0 ^ 3 - r ^ 3) / r ^ 2 := by unfold N; rw [eM]; field_simp
    rw [this]; have := pow_le_pow_left₀ hr.le h 3
    exact div_nonneg (mul_nonneg hq.le (by linarith)) (by positivity)
  have cN : ContinuousOn (N M q) (Ioi 0) := by
    intro r hr; have : r ^ 2 ≠ 0 := by have := mem_Ioi.1 hr; positivity
    unfold N; exact ContinuousAt.continuousWithinAt (by fun_prop (disch := assumption))
  have cl : Continuous (law a) := by unfold law; fun_prop
  refine ⟨r0, fun r => if r ≤ r0 then law a (N M q r) else N M q r, hp, ?_, ?_, ?_, ?_⟩
  · refine ContinuousOn.if ?_ ((cl.comp_continuousOn cN).mono fun x hx => hx.1) (cN.mono fun x hx => hx.1)
    intro r hr
    have : r = r0 := by
      have := frontier_le_subset_eq continuous_id continuous_const hr.2; simpa using this
    rw [this, z]; simp [law]
  · intro r hr h; simp only [h, if_true]; exact law_eq ha (pos r hr h)
  · intro r h
    rcases h.lt_or_eq with k | k
    · simp [not_le.2 k]
    · rw [← k]; simp [z, law]
  · intro r hr
    have : (-M / r0 - q * r0 ^ 2 / 2) - (-M / r - q * r ^ 2 / 2) = q * (r - r0) ^ 2 * (r + 2 * r0) / (2 * r) := by
      rw [eM]; field_simp; ring
    rw [this]; positivity

/-- the slide: t times the acceleration constant is the same as t^3 times the mass, with all lengths and pulls t times larger. q (Lambda) stays -/
theorem slide {a q M r g t : ℝ} (ht : 0 < t) (hr : 0 < r) :
    g ^ 2 = N M q r * (a + g) ↔ (t * g) ^ 2 = N (t ^ 3 * M) q (t * r) * (t * a + t * g) := by
  have e : N (t ^ 3 * M) q (t * r) = t * N M q r := by unfold N; field_simp
  rw [e]; constructor
  · intro h; linear_combination t ^ 2 * h
  · intro h; have k : t ^ 2 * (g ^ 2) = t ^ 2 * (N M q r * (a + g)) := by linear_combination h
    exact mul_left_cancel₀ (by positivity) k

/-- so a property of weak-field galaxies that respects the slide and holds for every mass at one a holds at every a -/
theorem no_weak_selection (P : ℝ → ℝ → Prop) (inv : ∀ a M t, 0 < t → P a M → P (t * a) (t ^ 3 * M)) {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (h : ∀ M, 0 < M → P a M) : ∀ M, 0 < M → P b M := by
  intro M hM
  have t : 0 < b / a := by positivity
  have := inv a (M / (b / a) ^ 3) (b / a) t (h _ (by positivity))
  rwa [div_mul_cancel₀ b ha.ne', mul_div_cancel₀ M (by positivity)] at this

/-- 6. for every kappa > 0 and every mass below the largest: inside, one metric for every lapse; at the balance radius both sides agree with no pull; outside, a clock that falls freely through the horizon -/
theorem no_selection {κ L M : ℝ} (hk : 0 < κ) (hL : 0 < L) (hM : 0 < M) (h : 9 * L * M ^ 2 < 1) :
    ∃ r0, 0 < r0 ∧ L * r0 ^ 2 < 1 ∧
      (∀ r Ap, 0 < r → r ≤ r0 → 0 ≤ Ap → ∃! y, (0 < y ∧ y ≤ 1) ∧
        y ^ 2 * (1 + 2 * r * Ap) = 1 - L * r ^ 2 - 2 * (κ * sqrt (L / (8 * π))) ^ 2 * r ^ 2 * w (Ap * y / (κ * sqrt (L / (8 * π))))) ∧
      f M L r0 = 1 - L * r0 ^ 2 - 2 * (κ * sqrt (L / (8 * π))) ^ 2 * r0 ^ 2 * w 0 ∧
      (∀ r, 0 < r → 0 ≤ (1 - L * r0 ^ 2) - f M L r) ∧ (∀ r, f M L r = 0 → 0 < (1 - L * r0 ^ 2) - f M L r) := by
  obtain ⟨r0, p, e, k⟩ := nariai hL hM h
  have a : 0 < κ * sqrt (L / (8 * π)) := by have := pi_pos; positivity
  refine ⟨r0, p, k, fun r Ap hr h1 hA => shape_unique a hL.le hr hA ?_, ?_, ?_, ?_⟩
  · have := pow_le_pow_left₀ hr.le h1 2; nlinarith
  · rw [e, balance p, w_zero]; ring
  · intro r hr; rw [e]; exact outside_ok hL hr p
  · intro r hf; rw [hf]; linarith

/-! Altered copies, each proved false -/
/-- the outside clock with half again the mass -/
theorem twin_mass : ¬ ∀ L r r0 : ℝ, 0 < L → 0 < r → 0 < r0 → 0 ≤ (1 - L * r0 ^ 2) - f (L * r0 ^ 3 / 6) L r := by
  intro h; have := h 1 1 1 one_pos one_pos one_pos; norm_num [f] at this
/-- the slide with t^2 in place of t^3 -/
theorem twin_slide : ¬ ∀ a q M r g t : ℝ, 0 < t → 0 < r → (g ^ 2 = N M q r * (a + g) → (t * g) ^ 2 = N (t ^ 2 * M) q (t * r) * (t * a + t * g)) := by
  intro h; have := h 0 0 1 1 1 2 (by norm_num) one_pos (by norm_num [N]); norm_num [N] at this
/-- no limit on the mass -/
theorem twin_nariai : ¬ ∀ L M : ℝ, 0 < L → 0 < M → ∃ r0, 0 < r0 ∧ M = L * r0 ^ 3 / 3 ∧ L * r0 ^ 2 < 1 := by
  intro h; obtain ⟨r, p, e, k⟩ := h 1 1 one_pos one_pos
  have : r < 1 := by nlinarith
  have : r ^ 3 < 1 := pow_lt_one₀ p.le this (by norm_num)
  linarith
/-- the metric function beyond the horizon scale -/
theorem twin_shape : ¬ ∀ a L r Ap : ℝ, 0 < a → 0 ≤ L → 0 < r → 0 ≤ Ap → ∃ y, (0 < y ∧ y ≤ 1) ∧ y ^ 2 * (1 + 2 * r * Ap) = 1 - L * r ^ 2 - 2 * a ^ 2 * r ^ 2 * w (Ap * y / a) := by
  intro h; obtain ⟨y, ⟨p, -⟩, e⟩ := h 1 2 1 0 one_pos (by norm_num) one_pos le_rfl
  norm_num [w] at e; nlinarith [sq_nonneg y]
/-- the coefficient without the law's saturation (x/(1+x)^2 replaced by x) is not always negative -/
theorem twin_degenerate : ¬ ∀ a r x y : ℝ, 0 < a → 0 < r → 0 < x → 0 < y →
    (2 * y - 2 * r * (a * x)) * (r * a / (1 + x) ^ 2) - 2 * r * a * y + 2 * a ^ 2 * r ^ 2 * x < 0 := by
  intro h; have := h 1 1 1 (1/2) one_pos one_pos one_pos (by norm_num); norm_num at this

end GAP
#print axioms GAP.shape_unique
#print axioms GAP.never_degenerates
#print axioms GAP.outside_ok
#print axioms GAP.horizon_crossed
#print axioms GAP.nariai
#print axioms GAP.held_horizon_rough
#print axioms GAP.gr_horizon_smooth
#print axioms GAP.no_held_hole
#print axioms GAP.weak_field
#print axioms GAP.slide
#print axioms GAP.no_weak_selection
#print axioms GAP.no_selection
#print axioms GAP.twin_mass
#print axioms GAP.twin_slide
#print axioms GAP.twin_nariai
#print axioms GAP.twin_shape
#print axioms GAP.twin_degenerate
