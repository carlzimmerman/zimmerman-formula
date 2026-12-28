import drv1_a27_rays

/-!
# R1 to R3 in the second reader's own words, and the proof that the two readings agree.

The metric is written out: ds^2 = -dT^2 + sum_i (dx_i + (v/r) x_i dT)^2 with v = sqrt(2M/r). Partial derivatives are
derivatives along the coordinate lines; the Christoffel symbols come from the explicit metric and its explicit inverse.
A light path is ONE curve c, twice differentiable, on an open interval that need not contain 0; the tangent is `deriv c`.
"Followed as far as it goes" means: no light path on a larger open interval continues it. Energy and angular momentum are
the products of the tangent with the time symmetry and with the three rotations. "From far away": somewhere on the path
r > 3M and dr/ds < 0.
-/

noncomputable section
namespace A27Reader
open Filter Set
open scoped Topology

/-- points (T, x, y, z). -/
abbrev P4 := Fin 4 → ℝ

/-- distance from the centre. -/
def r (p : P4) : ℝ := Real.sqrt (p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2)
/-- v/r, v = sqrt(2M/r) the speed of the falling frame. -/
def w (M : ℝ) (p : P4) : ℝ := Real.sqrt (2 * M / r p) / r p

/-- the metric g_ab, written out. -/
def met (M : ℝ) (a b : Fin 4) (p : P4) : ℝ :=
  ![![-(1 - 2 * M / r p), w M p * p 1, w M p * p 2, w M p * p 3],
    ![w M p * p 1, 1, 0, 0],
    ![w M p * p 2, 0, 1, 0],
    ![w M p * p 3, 0, 0, 1]] a b

/-- its inverse g^ab, written out. -/
def inv (M : ℝ) (a b : Fin 4) (p : P4) : ℝ :=
  ![![-1, w M p * p 1, w M p * p 2, w M p * p 3],
    ![w M p * p 1, 1 - (w M p * p 1) ^ 2, -(w M p ^ 2 * p 1 * p 2), -(w M p ^ 2 * p 1 * p 3)],
    ![w M p * p 2, -(w M p ^ 2 * p 1 * p 2), 1 - (w M p * p 2) ^ 2, -(w M p ^ 2 * p 2 * p 3)],
    ![w M p * p 3, -(w M p ^ 2 * p 1 * p 3), -(w M p ^ 2 * p 2 * p 3), 1 - (w M p * p 3) ^ 2]] a b

/-- the partial derivative along the coordinate line a. -/
def par (a : Fin 4) (F : P4 → ℝ) (p : P4) : ℝ := deriv (fun h : ℝ => F (p + h • Pi.single a (1:ℝ))) 0

/-- Christoffel symbols of the metric. -/
def Chr (M : ℝ) (a b c : Fin 4) (p : P4) : ℝ :=
  1 / 2 * ∑ d, inv M a d p * (par c (met M d b) p + par b (met M d c) p - par d (met M b c) p)

/-- the product g(u, v) at p. -/
def dot (M : ℝ) (p u v : P4) : ℝ := ∑ a, ∑ b, met M a b p * u a * v b

/-- a light path on J: off the centre, null, towards larger T, and its own acceleration is zero. -/
def Light (M : ℝ) (J : Set ℝ) (c : ℝ → P4) : Prop :=
  ∀ s ∈ J, 0 < r (c s) ∧ dot M (c s) (deriv c s) (deriv c s) = 0 ∧ 0 < deriv c s 0 ∧
    DifferentiableAt ℝ c s ∧ DifferentiableAt ℝ (deriv c) s ∧
      ∀ a, deriv (deriv c) s a + ∑ b, ∑ e, Chr M a b e (c s) * deriv c s b * deriv c s e = 0

/-- followed as far as it goes: a light path on a non-empty open interval that no larger open interval continues. -/
def Full (M : ℝ) (J : Set ℝ) (c : ℝ → P4) : Prop :=
  IsOpen J ∧ J.OrdConnected ∧ J.Nonempty ∧ Light M J c ∧
    ∀ (J' : Set ℝ) (c' : ℝ → P4), IsOpen J' → J'.OrdConnected → J ⊆ J' → Light M J' c' → (∀ s ∈ J, c' s = c s) → J' = J

/-- the time symmetry and the rotation in the plane (i, j). -/
def tim : P4 := Pi.single 0 1
def rot (i j : Fin 4) (p : P4) : P4 := p i • Pi.single j 1 - p j • Pi.single i 1

/-- energy and the size of the angular momentum. -/
def En (M : ℝ) (p u : P4) : ℝ := -dot M p u tim
def Lz (M : ℝ) (p u : P4) : ℝ :=
  Real.sqrt (dot M p u (rot 2 3 p) ^ 2 + dot M p u (rot 3 1 p) ^ 2 + dot M p u (rot 1 2 p) ^ 2)

/-- at s the path is beyond 3M and its radius shrinks. -/
def FarIn (M : ℝ) (J : Set ℝ) (c : ℝ → P4) (s : ℝ) : Prop := s ∈ J ∧ 3 * M < r (c s) ∧ deriv (fun t => r (c t)) s < 0

/-- angular momentum over energy at s. -/
def b (M : ℝ) (c : ℝ → P4) (s : ℝ) : ℝ := Lz M (c s) (deriv c s) / En M (c s) (deriv c s)

def MyR1 : Prop := ∀ (M : ℝ) (J : Set ℝ) (c : ℝ → P4) (s0 : ℝ), 0 < M → Full M J c → FarIn M J c s0 →
  b M c s0 < 3 * Real.sqrt 3 * M → ∃ S, J = Iio S ∧ StrictAntiOn (fun s => r (c s)) J ∧
    Tendsto (fun s => r (c s)) atBot atTop ∧ Tendsto (fun s => r (c s)) (𝓝[<] S) (𝓝 0)

def MyR2 : Prop := ∀ (M : ℝ) (J : Set ℝ) (c : ℝ → P4) (s0 : ℝ), 0 < M → Full M J c → FarIn M J c s0 →
  3 * Real.sqrt 3 * M < b M c s0 → J = univ ∧ ∃ m, s0 < m ∧ 3 * M < r (c m) ∧
    StrictAntiOn (fun s => r (c s)) (Iic m) ∧ StrictMonoOn (fun s => r (c s)) (Ici m) ∧
    Tendsto (fun s => r (c s)) atBot atTop ∧ Tendsto (fun s => r (c s)) atTop atTop

def MyR3 : Prop := ∀ (M : ℝ) (J : Set ℝ) (c : ℝ → P4) (s0 : ℝ), 0 < M → Full M J c → FarIn M J c s0 →
  b M c s0 = 3 * Real.sqrt 3 * M → J = univ ∧ StrictAnti (fun s => r (c s)) ∧ (∀ s, 3 * M < r (c s)) ∧
    Tendsto (fun s => r (c s)) atBot atTop ∧ Tendsto (fun s => r (c s)) atTop (𝓝 (3 * M))

/-! ## The dictionary -/
open DRV1.A27 HIL1

variable {M : ℝ}

lemma r_eq (p : P4) : r p = OPR2.rad p := rfl

lemma w_eq (M : ℝ) (p : P4) : w M p = al M p := by
  unfold w al OPR2.aR BHS1.A5.vS BHS1.A5.wS r OPR2.rad
  rw [one_mul]; congr 2; ring

lemma w_sq (hM : 0 < M) (p : P4) : w M p ^ 2 * (p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2) = 2 * M / r p := by
  have h2 : p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2 = r p ^ 2 := (Real.sq_sqrt (by positivity)).symm
  have h0 : 0 ≤ r p := Real.sqrt_nonneg _
  rw [h2]
  rcases h0.eq_or_lt with h | h
  · simp [← h]
  · unfold w; rw [div_pow, Real.sq_sqrt (by positivity)]; field_simp

/-- the explicit inverse is the inverse. -/
lemma inv_met (hM : 0 < M) (p : P4) (a c : Fin 4) : ∑ d, inv M a d p * met M d c p = if a = c then 1 else 0 := by
  have h := w_sq hM p
  fin_cases a <;> fin_cases c <;> simp [Fin.sum_univ_four, inv, met] <;> first | ring1 | skip
  · linear_combination h
  · linear_combination (-(w M p * p 1)) * h
  · linear_combination (-(w M p * p 2)) * h
  · linear_combination (-(w M p * p 3)) * h

/-- my metric is the project's lowered metric, everywhere. -/
lemma met_low (hM : 0 < M) (a d : Fin 4) : met M a d = low (hole M) a d := by
  funext p
  have h := w_sq hM p
  rw [low_hole]
  simp only [OPR2.nL, OPR2.flow_apply]
  have e : OPR2.aR 1 M 0 (OPR2.rad p) = w M p := (w_eq M p).symm
  fin_cases a <;> fin_cases d <;> simp [met, e]
  linear_combination -h

lemma inv_hole (M : ℝ) (a d : Fin 4) (p : P4) : inv M a d p = hole M a d p := by
  have e : OPR2.aR 1 M 0 (OPR2.rad p) = w M p := (w_eq M p).symm
  unfold hole OPR2.cG
  simp only [OPR2.flow_apply, e]
  fin_cases a <;> fin_cases d <;> simp [inv] <;> ring

/-- my partial derivative is the project's, for every function. -/
lemma par_pd (a : Fin 4) (F : P4 → ℝ) (p : P4) : par a F p = BHS1.A5.pd a F p := by
  have h : (fun t => F (Function.update p a t)) = fun t => (fun h : ℝ => F (p + h • Pi.single a (1:ℝ))) (t - p a) := by
    funext t; congr 1; funext i
    by_cases hi : i = a
    · subst hi; simp
    · simp [hi]
  unfold par BHS1.A5.pd
  rw [h]
  have e := deriv_comp_sub_const (𝕜 := ℝ) (fun h : ℝ => F (p + h • Pi.single a (1:ℝ))) (p a) (p a)
  rw [sub_self] at e
  exact e.symm

/-- my Christoffel symbols are the project's. -/
lemma Chr_Gam (hM : 0 < M) (a d e : Fin 4) (p : P4) : Chr M a d e p = GamG (hole M) a d e p := by
  unfold Chr GamG
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [par_pd, par_pd, par_pd, inv_hole, met_low hM, met_low hM, met_low hM]; ring

lemma dot_square (hM : 0 < M) (p u : P4) : dot M p u u = square M p u := by
  unfold dot square; simp only [met_low hM]

lemma acc_iff (hM : 0 < M) (p u q : P4) :
    (∀ a, q a + ∑ i, ∑ e, Chr M a i e p * u i * u e = 0) ↔ q = bend M p u := by
  simp only [Chr_Gam hM]
  constructor
  · intro h; funext a; unfold bend; linarith [h a]
  · intro h a; rw [h]; unfold bend; ring

lemma En_energy (hM : 0 < M) (p u : P4) : En M p u = energy M p u := by
  unfold En energy mom dot tim
  simp only [met_low hM]
  simp [Fin.sum_univ_four, Pi.single_apply, low_hole, OPR2.nL]

lemma Lz_len (hM : 0 < M) (p u : P4) : Lz M p u = len (cross p (mom M p u)) := by
  have h : ∀ i j, dot M p u (rot i j p) = p i * mom M p u j - p j * mom M p u i := by
    intro i j
    have sym : ∀ a c, low (hole M) a c p = low (hole M) c a p := by
      intro a c; rw [low_hole, low_hole]; fin_cases a <;> fin_cases c <;> simp [OPR2.nL]
    have hd : ∀ v : P4, dot M p u v = ∑ c, v c * mom M p u c := by
      intro v
      unfold dot mom
      simp only [met_low hM]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun c _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [sym a c]; ring
    rw [hd]
    unfold rot
    simp [sub_mul, Finset.sum_sub_distrib, Pi.single_apply]
  unfold Lz len
  rw [h, h, h]
  rfl

/-- a light path is a project ray with k = deriv c. -/
lemma ray_of_light (hM : 0 < M) {J : Set ℝ} {c : ℝ → P4} (h : Light M J c) : Ray M J c (deriv c) := fun s hs => by
  obtain ⟨h1, h2, h3, h4, h5, h6⟩ := h s hs
  refine ⟨⟨h1, by rw [← dot_square hM]; exact h2, h3⟩, h4.hasDerivAt, ?_⟩
  rw [← (acc_iff hM _ _ _).mp h6]; exact h5.hasDerivAt

/-- a project ray on an open range is a light path, and its k is `deriv x`. -/
lemma light_of_ray (hM : 0 < M) {J : Set ℝ} (hJ : IsOpen J) {x k : ℝ → P4} (h : Ray M J x k) :
    Light M J x ∧ ∀ s ∈ J, deriv x s = k s := by
  have e : ∀ s ∈ J, deriv x s = k s := fun s hs => (h s hs).2.1.deriv
  refine ⟨fun s hs => ?_, e⟩
  obtain ⟨⟨h1, h2, h3⟩, h4, h5⟩ := h s hs
  have h6 : HasDerivAt (deriv x) (bend M (x s) (k s)) s :=
    h5.congr_of_eventuallyEq (by filter_upwards [hJ.mem_nhds hs] with t ht using e t ht)
  rw [e s hs]
  exact ⟨h1, by rw [dot_square hM]; exact h2, h3, h4.differentiableAt, h6.differentiableAt,
    (acc_iff hM _ _ _).mpr h6.deriv⟩

/-- moving the zero of the parameter. -/
lemma light_shift {J : Set ℝ} {c : ℝ → P4} (h : Light M J c) (a : ℝ) :
    Light M ((fun s => s + a) ⁻¹' J) fun s => c (s + a) := by
  have e : deriv (fun s => c (s + a)) = fun s => deriv c (s + a) := by funext s; exact deriv_comp_add_const c a s
  intro s hs
  obtain ⟨h1, h2, h3, h4, h5, h6⟩ := h (s + a) hs
  rw [e]
  refine ⟨h1, h2, h3, ?_, ?_, ?_⟩
  · exact h4.comp s (f := fun s => s + a) (differentiableAt_id.add_const a)
  · exact h5.comp s (f := fun s => s + a) (differentiableAt_id.add_const a)
  · rw [deriv_comp_add_const]; exact h6

lemma full_shift {J : Set ℝ} {c : ℝ → P4} (h : Full M J c) (a : ℝ) :
    Full M ((fun s => s + a) ⁻¹' J) fun s => c (s + a) := by
  obtain ⟨op, oc, ⟨s1, hs1⟩, hl, hm⟩ := h
  have cont : ∀ a : ℝ, Continuous fun s : ℝ => s + a := fun a => continuous_id.add continuous_const
  have conv : ∀ (a : ℝ) {K : Set ℝ}, K.OrdConnected → ((fun s => s + a) ⁻¹' K).OrdConnected := fun a K hK =>
    ⟨fun x hx y hy z hz => hK.out hx hy ⟨by linarith [hz.1], by linarith [hz.2]⟩⟩
  refine ⟨op.preimage (cont a), conv a oc, ⟨s1 - a, by simpa using hs1⟩, light_shift hl a, ?_⟩
  intro J' c' op' oc' sub hl' eq
  have := hm ((fun s => s + -a) ⁻¹' J') (fun s => c' (s + -a)) (op'.preimage (cont (-a))) (conv (-a) oc')
    (fun s hs => sub (by simpa using hs)) (light_shift hl' (-a)) (fun s hs => by
      have h1 := eq (s + -a) (by simpa using hs)
      simpa using h1)
  rw [← this]; ext s; simp

/-- **"As far as it goes" is the same thing in both readings**: my non-extendable paths through parameter 0 are the
project's whole rays with the aim (c 0, c' 0). -/
theorem full_whole (hM : 0 < M) {J : Set ℝ} {c : ℝ → P4} (h0 : (0:ℝ) ∈ J) :
    Full M J c ↔ Whole M J c (deriv c) (c 0) (deriv c 0) := by
  constructor
  · rintro ⟨op, oc, -, hl, hm⟩
    have hr := ray_of_light hM hl
    obtain ⟨J1, x, k, hw⟩ := wholeRays M (c 0) (deriv c 0) hM (hr 0 h0).1
    obtain ⟨op1, pc1, h01, hr1, ex, ek, hmax⟩ := id hw
    obtain ⟨sub, eq⟩ := hmax J c (deriv c) op oc.isPreconnected h0 hr rfl rfl
    have e := hm J1 x op1 pc1.ordConnected sub (light_of_ray hM op1 hr1).1 fun s hs => (eq s hs).1.symm
    subst e
    refine ⟨op, oc.isPreconnected, h0, hr, rfl, rfl, fun J' x' k' a1 a2 a3 a4 a5 a6 => ?_⟩
    obtain ⟨b1, b2⟩ := hmax J' x' k' a1 a2 a3 a4 a5 a6
    exact ⟨b1, fun s hs => ⟨(b2 s hs).1.trans (eq s (b1 hs)).1.symm, (b2 s hs).2.trans (eq s (b1 hs)).2.symm⟩⟩
  · rintro ⟨op, pc, -, hr, -, -, hm⟩
    refine ⟨op, pc.ordConnected, ⟨0, h0⟩, (light_of_ray hM op hr).1, fun J' c' op' oc' sub hl' eq => ?_⟩
    have ed : deriv c' 0 = deriv c 0 :=
      Filter.EventuallyEq.deriv_eq (by filter_upwards [op.mem_nhds h0] with t ht using eq t ht)
    exact subset_antisymm (hm J' c' (deriv c') op' oc'.isPreconnected (sub h0) (ray_of_light hM hl') (eq 0 h0) ed).1 sub

/-- a project whole ray is one of my full paths. -/
lemma full_of_whole (hM : 0 < M) {J : Set ℝ} {x k : ℝ → P4} {x0 k0 : P4} (hw : Whole M J x k x0 k0) :
    Full M J x ∧ deriv x 0 = k0 := by
  obtain ⟨op, pc, h0, hr, ex, ek, hm⟩ := hw
  obtain ⟨hl, e⟩ := light_of_ray hM op hr
  refine ⟨(full_whole hM h0).mpr ⟨op, pc, h0, ray_of_light hM hl, rfl, rfl, fun J' x' k' a1 a2 a3 a4 a5 a6 => ?_⟩,
    (e 0 h0).trans ek⟩
  obtain ⟨b1, b2⟩ := hm J' x' k' a1 a2 a3 a4 (a5.trans ex) (a6.trans ((e 0 h0).trans ek))
  exact ⟨b1, fun s hs => ⟨(b2 s hs).1, (b2 s hs).2.trans (e s (b1 hs)).symm⟩⟩

/-- dr/ds < 0 is the project's `Inward`. -/
lemma inward (hM : 0 < M) {J : Set ℝ} {c : ℝ → P4} (h : Light M J c) {s : ℝ} (hs : s ∈ J) :
    deriv (fun t => r (c t)) s < 0 ↔ Inward (c s) (deriv c s) := by
  have hr := ray_of_light hM h s hs
  have g : Geo M c (deriv c) s := ⟨hr.1.1, hr.2.1, hr.2.2⟩
  rw [inward_iff hr.1.1, ← g.dr.deriv]
  exact Iff.rfl

/-- **"From far away" is the same thing in both readings.** -/
theorem far_iff (hM : 0 < M) {J : Set ℝ} {c : ℝ → P4} (h : Light M J c) (h0 : (0:ℝ) ∈ J) :
    FarIn M J c 0 ↔ FromAfar M (c 0) (deriv c 0) := by
  unfold FarIn FromAfar
  rw [inward hM h h0]
  exact ⟨fun a => ⟨(ray_of_light hM h 0 h0).1, a.2.1, a.2.2⟩, fun a => ⟨h0, a.2.1, a.2.2⟩⟩

/-- **the impact parameter is the same number.** -/
theorem b_impact (hM : 0 < M) (c : ℝ → P4) (s : ℝ) : b M c s = impact M (c s) (deriv c s) := by
  unfold b impact; rw [Lz_len hM, En_energy hM]

/-! ## The bridge: a full path with a far moment s0 is, shifted, a whole ray from afar -/

lemma bridge (hM : 0 < M) {J : Set ℝ} {c : ℝ → P4} {s0 : ℝ} (hf : Full M J c) (hs : FarIn M J c s0) :
    Whole M ((fun s => s + s0) ⁻¹' J) (fun s => c (s + s0)) (deriv fun s => c (s + s0)) (c s0) (deriv c s0) ∧
      FromAfar M (c s0) (deriv c s0) ∧ b M c s0 = impact M (c s0) (deriv c s0) := by
  have h0 : (0:ℝ) ∈ (fun s => s + s0) ⁻¹' J := by simpa using hs.1
  have h1 := (full_whole hM h0).mp (full_shift hf s0)
  have e : deriv (fun s => c (s + s0)) 0 = deriv c s0 := by rw [deriv_comp_add_const, zero_add]
  rw [e] at h1
  simp only [zero_add] at h1
  have hr := (ray_of_light hM hf.2.2.2.1 s0 hs.1).1
  exact ⟨h1, ⟨hr, hs.2.1, (inward hM hf.2.2.2.1 hs.1).mp hs.2.2⟩, b_impact hM c s0⟩

/-- the other way: a project whole ray from afar is a full path whose far moment is 0. -/
lemma egdirb (hM : 0 < M) {J : Set ℝ} {x k : ℝ → P4} {x0 k0 : P4} (hw : Whole M J x k x0 k0) (hf : FromAfar M x0 k0) :
    Full M J x ∧ FarIn M J x 0 ∧ b M x 0 = impact M x0 k0 := by
  obtain ⟨h1, h2⟩ := full_of_whole hM hw
  have ex := hw.2.2.2.2.1
  refine ⟨h1, (far_iff hM h1.2.2.2.1 hw.2.2.1).mpr (by rw [ex, h2]; exact hf), by rw [b_impact hM, ex, h2]⟩

section shift
variable {c : ℝ → P4} {a : ℝ} {l : Filter ℝ}

lemma back_bot (h : Tendsto (fun s => OPR2.rad (c (s + a))) atBot l) : Tendsto (fun s => r (c s)) atBot l := by
  have h1 := h.comp (tendsto_atBot_add_const_right atBot (-a) tendsto_id)
  refine h1.congr fun s => ?_
  simp [r_eq]
lemma back_top (h : Tendsto (fun s => OPR2.rad (c (s + a))) atTop l) : Tendsto (fun s => r (c s)) atTop l := by
  have h1 := h.comp (tendsto_atTop_add_const_right atTop (-a) tendsto_id)
  refine h1.congr fun s => ?_
  simp [r_eq]
end shift

/-- **R1: each reading implies the other.** -/
theorem r1_iff : MyR1 ↔ FallsIn := by
  constructor
  · intro H M x0 k0 hM hf hb
    obtain ⟨J, x, k, hw⟩ := wholeRays M x0 k0 hM hf.1
    obtain ⟨h1, h2, h3⟩ := egdirb hM hw hf
    obtain ⟨S, rfl, anti, inf, zero⟩ := H M J x 0 hM h1 h2 (by rw [h3]; exact hb)
    exact ⟨S, x, k, hw, anti, inf, zero⟩
  · intro H M J c s0 hM hf hs hb
    obtain ⟨hw, ha, e⟩ := bridge hM hf hs
    obtain ⟨S, x, k, hw', anti, inf, zero⟩ := H M _ _ hM ha (by rw [← e]; exact hb)
    obtain ⟨hJ, eq⟩ := whole_unique hw' hw
    have eq1 : ∀ s < S, r (c (s + s0)) = OPR2.rad (x s) := fun s h => by rw [(eq s h).1.symm, r_eq]
    have mem : ∀ s, s ∈ J ↔ s < S + s0 := fun s => by
      have h1 : s - s0 ∈ (fun s => s + s0) ⁻¹' J ↔ s - s0 ∈ Iio S := by rw [hJ]
      simp only [mem_preimage, sub_add_cancel, mem_Iio] at h1
      rw [h1]; constructor <;> intro h <;> linarith
    refine ⟨S + s0, by ext s; exact mem s, ?_, ?_, ?_⟩
    · intro s hs t ht hst
      have hs' := (mem s).mp hs
      have ht' := (mem t).mp ht
      have := anti (a := s - s0) (b := t - s0) (by show _ < S; linarith) (by show _ < S; linarith) (by linarith)
      simp only [← eq1 _ (show t - s0 < S by linarith), ← eq1 _ (show s - s0 < S by linarith), sub_add_cancel] at this
      exact this
    · refine back_bot (a := s0) (inf.congr' ?_)
      filter_upwards [Iio_mem_atBot S] with s h using (eq1 s h).symm
    · have h1 : Tendsto (fun s => s - s0) (𝓝[<] (S + s0)) (𝓝[<] S) := by
        refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
        · have : Tendsto (fun s => s - s0) (𝓝 (S + s0)) (𝓝 (S + s0 - s0)) := (continuous_id.sub continuous_const).tendsto _
          rw [add_sub_cancel_right] at this
          exact this.mono_left nhdsWithin_le_nhds
        · filter_upwards [self_mem_nhdsWithin] with s (h : s < S + s0)
          show s - s0 < S; linarith
      refine (zero.comp h1).congr' ?_
      filter_upwards [self_mem_nhdsWithin] with s (h : s < S + s0)
      show OPR2.rad (x (s - s0)) = _
      rw [← eq1 _ (by linarith), sub_add_cancel]

lemma all_of (a : ℝ) {J : Set ℝ} (h : (fun s => s + a) ⁻¹' J = univ) : J = univ := by
  ext s
  have : s - a ∈ (fun s => s + a) ⁻¹' J := by rw [h]; trivial
  simpa using this

/-- **R2: each reading implies the other.** -/
theorem r2_iff : MyR2 ↔ TurnsRound := by
  constructor
  · intro H M x0 k0 hM hf hb
    obtain ⟨J, x, k, hw⟩ := wholeRays M x0 k0 hM hf.1
    obtain ⟨h1, h2, h3⟩ := egdirb hM hw hf
    obtain ⟨rfl, m, h⟩ := H M J x 0 hM h1 h2 (by rw [h3]; exact hb)
    exact ⟨m, x, k, hw, h⟩
  · intro H M J c s0 hM hf hs hb
    obtain ⟨hw, ha, e⟩ := bridge hM hf hs
    obtain ⟨m, x, k, hw', hm, h3, anti, mono, inf, inf'⟩ := H M _ _ hM ha (by rw [← e]; exact hb)
    obtain ⟨hJ, eq⟩ := whole_unique hw' hw
    have eq1 : (fun s => OPR2.rad (x s)) = fun s => OPR2.rad (c (s + s0)) := funext fun s => by rw [(eq s trivial).1]
    have eq2 : ∀ s, r (c s) = OPR2.rad (x (s - s0)) := fun s => by
      have := congrFun eq1 (s - s0); simp only [sub_add_cancel] at this; rw [this, r_eq]
    refine ⟨all_of s0 hJ, m + s0, by linarith, by rw [eq2, add_sub_cancel_right]; exact h3, ?_, ?_, ?_, ?_⟩
    · intro s hs t ht hst
      simp only [eq2]
      exact anti (by show _ ≤ m; linarith [mem_Iic.mp hs]) (by show _ ≤ m; linarith [mem_Iic.mp ht]) (by linarith)
    · intro s hs t ht hst
      simp only [eq2]
      exact mono (by show m ≤ _; linarith [mem_Ici.mp hs]) (by show m ≤ _; linarith [mem_Ici.mp ht]) (by linarith)
    · rw [eq1] at inf; exact back_bot inf
    · rw [eq1] at inf'; exact back_top inf'

/-- **R3: each reading implies the other.** -/
theorem r3_iff : MyR3 ↔ WindsDown := by
  constructor
  · intro H M x0 k0 hM hf hb
    obtain ⟨J, x, k, hw⟩ := wholeRays M x0 k0 hM hf.1
    obtain ⟨h1, h2, h3⟩ := egdirb hM hw hf
    obtain ⟨rfl, h⟩ := H M J x 0 hM h1 h2 (by rw [h3]; exact hb)
    exact ⟨x, k, hw, h⟩
  · intro H M J c s0 hM hf hs hb
    obtain ⟨hw, ha, e⟩ := bridge hM hf hs
    obtain ⟨x, k, hw', anti, out, inf, lim⟩ := H M _ _ hM ha (by rw [← e]; exact hb)
    obtain ⟨hJ, eq⟩ := whole_unique hw' hw
    have eq1 : (fun s => OPR2.rad (x s)) = fun s => OPR2.rad (c (s + s0)) := funext fun s => by rw [(eq s trivial).1]
    have eq2 : ∀ s, r (c s) = OPR2.rad (x (s - s0)) := fun s => by
      have := congrFun eq1 (s - s0); simp only [sub_add_cancel] at this; rw [this, r_eq]
    refine ⟨all_of s0 hJ, fun s t hst => ?_, fun s => by rw [eq2]; exact out _, ?_, ?_⟩
    · simp only [eq2]; exact anti (by linarith)
    · rw [eq1] at inf; exact back_bot inf
    · rw [eq1] at lim; exact back_top lim

theorem myR1 : MyR1 := r1_iff.mpr fallsIn
theorem myR2 : MyR2 := r2_iff.mpr turnsRound
theorem myR3 : MyR3 := r3_iff.mpr windsDown

/-- "from far away" in the plain sense: a full path has a moment beyond 3M with shrinking radius IF AND ONLY IF, followed
back, its parameter runs to minus infinity and its radius to plus infinity. -/
theorem from_far_means_from_infinity (hM : 0 < M) {J : Set ℝ} {c : ℝ → P4} (hf : Full M J c) :
    (∃ s0, FarIn M J c s0) ↔ ((∃ s1, Iic s1 ⊆ J) ∧ Tendsto (fun s => r (c s)) atBot atTop) := by
  constructor
  · rintro ⟨s0, hs⟩
    rcases lt_trichotomy (b M c s0) (3 * Real.sqrt 3 * M) with h | h | h
    · obtain ⟨S, hJ, -, inf, -⟩ := myR1 M J c s0 hM hf hs h
      exact ⟨⟨S - 1, fun s hs' => by rw [hJ]; show s < S; linarith [mem_Iic.mp hs']⟩, inf⟩
    · obtain ⟨hJ, -, -, inf, -⟩ := myR3 M J c s0 hM hf hs h
      exact ⟨⟨0, by rw [hJ]; exact subset_univ _⟩, inf⟩
    · obtain ⟨hJ, m, -, -, -, -, inf, -⟩ := myR2 M J c s0 hM hf hs h
      exact ⟨⟨0, by rw [hJ]; exact subset_univ _⟩, inf⟩
  · rintro ⟨⟨s1, sub⟩, inf⟩
    obtain ⟨t, ht⟩ := (((inf.eventually_gt_atTop (3 * M)).and (Iic_mem_atBot s1))).exists_forall_of_atBot
    obtain ⟨u, hu1, hu2⟩ := ((inf.eventually_gt_atTop (r (c t))).and (Iio_mem_atBot t)).exists
    have hd : ∀ s ≤ t, HasDerivAt (fun t => r (c t)) (deriv (fun t => r (c t)) s) s := fun s h => by
      have hr := ray_of_light hM hf.2.2.2.1 s (sub (ht s h).2)
      exact (Geo.dr (M := M) ⟨hr.1.1, hr.2.1, hr.2.2⟩).differentiableAt.hasDerivAt
    have hut : u < t := hu2
    obtain ⟨m, hm, e⟩ := exists_hasDerivAt_eq_slope (fun t => r (c t)) (deriv fun t => r (c t)) hut
      (fun s hs => (hd s hs.2).continuousAt.continuousWithinAt) (fun s hs => hd s hs.2.le)
    refine ⟨m, sub (ht m hm.2.le).2, (ht m hm.2.le).1, ?_⟩
    rw [e]
    exact div_neg_of_neg_of_pos (by linarith) (by linarith)

end A27Reader

#print axioms A27Reader.inv_met
#print axioms A27Reader.full_whole
#print axioms A27Reader.far_iff
#print axioms A27Reader.b_impact
#print axioms A27Reader.r1_iff
#print axioms A27Reader.r2_iff
#print axioms A27Reader.r3_iff
#print axioms A27Reader.myR1
#print axioms A27Reader.myR2
#print axioms A27Reader.myR3
#print axioms A27Reader.from_far_means_from_infinity

