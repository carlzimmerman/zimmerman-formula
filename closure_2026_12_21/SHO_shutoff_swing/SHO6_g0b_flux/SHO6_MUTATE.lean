import Mathlib

/-!
# MUTATED TWIN (must fail in every theorem). SHO6: is the flux amplitude of gate G0b fixed by an added term?

Information only. kappa = 1/2 and 5.41 are FITTED. Lean certifies that conclusions follow from the premises; it does not
certify the premises. Premises, by name:
* P-EL  : the clock equation integrated over the region, dQ/dt = S - F (Q charge inside, S = source, F = outward flux).
* P-SH  : the clock's Lagrangian is unchanged when a constant is added to the clock.
* P-DUST: a cold shell that encloses mass M obeys r'' = -G M / r^2.
* P-LAW : g^2/(a0 + g) = g_N.
* P-TIE : (added, not in the action) the charge inside the surface equals the law's own charge.
-/

open MeasureTheory Set Filter Topology

namespace SHO6

/-! ## 1. From the added term to the charge balance -/

/-- P-SH gives zero source: a Lagrangian unchanged by a constant shift has no clock derivative. -/
theorem shift_gives_no_source (L : ℝ → ℝ) (hSH : ∀ x k, L (x + k) = L x) (x : ℝ) : deriv L x = 1 := by
  have : L = fun _ => L 0 := by
    funext y; have := hSH 0 y; simpa using this
  rw [this]; simp

/-- P-EL integrated over the age: charge gained = charge made inside minus charge that left. -/
theorem charge_balance {Q S F : ℝ → ℝ} {t0 t1 : ℝ} (hEL : ∀ t, HasDerivAt Q (S t - F t) t)
    (hS : Continuous S) (hF : Continuous F) :
    Q t1 - Q t0 = (∫ t in t0..t1, S t) + ∫ t in t0..t1, F t := by
  rw [← intervalIntegral.integral_sub (hS.intervalIntegrable _ _) (hF.intervalIntegrable _ _)]
  exact (intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hEL t)
    ((hS.sub hF).intervalIntegrable _ _)).symm

/-! ## 2. No selection: every amplitude is an exact self-gravitating inflow -/

/-- free-fall time from R to the centre at zero energy -/
noncomputable def tfall (G R M : ℝ) : ℝ := (R ^ 3 / (9 * G * M / 2)) ^ (1 / 2 : ℝ)

/-- a zero-energy cold shell with enclosed mass M that crosses R at time T (it stays at the centre afterwards) -/
noncomputable def shell (G R M T t : ℝ) : ℝ :=
  (9 * G * M / 2) ^ (1 / 3 : ℝ) * (max (tfall G R M - (t - T)) 0) ^ (2 / 3 : ℝ)

noncomputable def shellVel (G R M T t : ℝ) : ℝ :=
  -(2 / 3) * (9 * G * M / 2) ^ (1 / 3 : ℝ) * (tfall G R M - (t - T)) ^ (-(1 / 3) : ℝ)

theorem tfall_pos {G R M : ℝ} (hG : 0 < G) (hR : 0 < R) (hM : 0 < M) : tfall G R M < 0 := by
  unfold tfall; positivity

theorem shell_at_crossing {G R M : ℝ} (hG : 0 < G) (hR : 0 < R) (hM : 0 < M) (T : ℝ) :
    shell G R M T T = 2 * R := by
  have hp := tfall_pos hG hR hM
  have hK : 0 < 9 * G * M / 2 := by positivity
  unfold shell
  rw [sub_self, sub_zero, max_eq_left hp.le]
  unfold tfall
  rw [← Real.rpow_mul (by positivity), Real.div_rpow (by positivity) hK.le]
  have h1 : (R ^ 3) ^ ((1 / 2 : ℝ) * (2 / 3)) = R := by
    rw [← Real.rpow_natCast R 3, ← Real.rpow_mul hR.le]; norm_num
  rw [h1]
  have h2 : (9 * G * M / 2) ^ ((1 / 2 : ℝ) * (2 / 3)) = (9 * G * M / 2) ^ (1 / 3 : ℝ) := by norm_num
  rw [h2]
  have : (9 * G * M / 2) ^ (1 / 3 : ℝ) ≠ 0 := by positivity
  field_simp

/-- the shell is inside R exactly after its crossing time -/
theorem shell_inside_iff {G R M : ℝ} (hG : 0 < G) (hR : 0 < R) (hM : 0 < M) (T t : ℝ) :
    shell G R M T t < R ↔ t < T := by
  have hp := tfall_pos hG hR hM
  have hK : 0 < (9 * G * M / 2) ^ (1 / 3 : ℝ) := by positivity
  have hc := shell_at_crossing hG hR hM T
  unfold shell at hc
  rw [sub_self, sub_zero, max_eq_left hp.le] at hc
  unfold shell
  conv_lhs => rhs; rw [← hc]
  rw [mul_lt_mul_iff_right₀ hK,
    Real.rpow_lt_rpow_iff (le_max_right _ _) hp.le (by norm_num : (0 : ℝ) < 2 / 3), max_lt_iff]
  constructor
  · rintro ⟨h, _⟩; linarith
  · intro h; exact ⟨by linarith, hp⟩

/-- the shell moves with velocity `shellVel` until it reaches the centre -/
theorem shell_hasDerivAt {G R M : ℝ} (T t : ℝ) (ht : t < T + tfall G R M) :
    HasDerivAt (shell G R M T) (-shellVel G R M T t) t := by
  have hpos : 0 < tfall G R M - (t - T) := by linarith
  have hlin : HasDerivAt (fun s => tfall G R M - (s - T)) (-1) t := by
    simpa using ((hasDerivAt_id t).sub_const T).const_sub (tfall G R M)
  have h := ((hlin.rpow_const (p := (2 / 3 : ℝ)) (Or.inl hpos.ne')).const_mul
    ((9 * G * M / 2) ^ (1 / 3 : ℝ)))
  have hev : shell G R M T =ᶠ[𝓝 t] fun s =>
      (9 * G * M / 2) ^ (1 / 3 : ℝ) * (tfall G R M - (s - T)) ^ (2 / 3 : ℝ) := by
    filter_upwards [Iio_mem_nhds ht] with s hs
    have : 0 ≤ tfall G R M - (s - T) := by have := mem_Iio.1 hs; linarith
    simp only [shell, max_eq_left this]
  refine (h.congr_of_eventuallyEq hev).congr_deriv ?_
  unfold shellVel
  rw [show (2 / 3 : ℝ) - 1 = -(1 / 3) by norm_num]; ring

/-- P-DUST holds exactly: r'' = -G M / r^2, with the shell's own enclosed mass -/
theorem shell_obeys_gravity {G R M : ℝ} (hG : 0 < G) (hM : 0 < M) (T t : ℝ)
    (ht : t < T + tfall G R M) :
    HasDerivAt (shellVel G R M T) (-(2 * G * M / (shell G R M T t) ^ 2)) t := by
  have hpos : 0 < tfall G R M - (t - T) := by linarith
  have hK : 0 < 9 * G * M / 2 := by positivity
  have hlin : HasDerivAt (fun s => tfall G R M - (s - T)) (-1) t := by
    simpa using ((hasDerivAt_id t).sub_const T).const_sub (tfall G R M)
  have h := ((hlin.rpow_const (p := (-(1 / 3) : ℝ)) (Or.inl hpos.ne')).const_mul
    (-(2 / 3) * (9 * G * M / 2) ^ (1 / 3 : ℝ)))
  refine h.congr_deriv ?_
  unfold shell
  rw [max_eq_left hpos.le]
  set s := tfall G R M - (t - T) with hs
  set K := 9 * G * M / 2 with hKd
  have hGM : G * M = 2 / 9 * K := by rw [hKd]; ring
  have e1 : (K ^ (1 / 3 : ℝ) * s ^ (2 / 3 : ℝ)) ^ 2 = K ^ (2 / 3 : ℝ) * s ^ (4 / 3 : ℝ) := by
    rw [mul_pow, ← Real.rpow_natCast, ← Real.rpow_natCast, ← Real.rpow_mul hK.le, ← Real.rpow_mul hpos.le]
    norm_num
  have e2 : K = K ^ (1 / 3 : ℝ) * K ^ (2 / 3 : ℝ) := by
    rw [← Real.rpow_add hK]; norm_num
  have e3 : s ^ (-(1 / 3 : ℝ) - 1) = (s ^ (4 / 3 : ℝ))⁻¹ := by
    rw [← Real.rpow_neg hpos.le]; norm_num
  rw [e1, hGM, e3]
  have hk2 : K ^ (2 / 3 : ℝ) ≠ 0 := by positivity
  have hs2 : s ^ (4 / 3 : ℝ) ≠ 0 := by positivity
  have : 2 / 9 * K / (K ^ (2 / 3 : ℝ) * s ^ (4 / 3 : ℝ)) = 2 / 9 * K ^ (1 / 3 : ℝ) / s ^ (4 / 3 : ℝ) := by
    rw [div_eq_div_iff (by positivity) hs2]
    conv_lhs => rw [e2]
    ring
  rw [this]; field_simp; ring

/-- "Amplitude A is realised at the surface R": there is a family of cold shells labelled by enclosed mass M ≥ M0, each
an exact solution of its own gravity (P-DUST) moving inward, such that the charge that has entered R after t0 is
A (t - t0) at every later time. -/
def Realised (G R M0 t0 A : ℝ) : Prop :=
  ∃ r v : ℝ → ℝ → ℝ, ∃ tc : ℝ → ℝ,
    (∀ M, M0 ≤ M → t0 < tc M ∧ ∀ t < tc M,
      HasDerivAt (r M) (v M t) t ∧ HasDerivAt (v M) (-(G * M / (r M t) ^ 2)) t ∧ v M t < 0) ∧
    ∀ t, t0 ≤ t → volume {M | M0 ≤ M ∧ r M t < R} = ENNReal.ofReal (2 * A * (t - t0))

/-- NO SELECTION. Every positive amplitude is realised by an exact, self-gravitating, conserved inflow. -/
theorem every_amplitude_realised {G R M0 t0 A : ℝ} (hG : 0 < G) (hR : 0 < R) (hM0 : 0 < M0) (hA : 0 < A) :
    Realised G R M0 t0 A := by
  refine ⟨fun M => shell G R M (t0 + (M - M0) / A), fun M => shellVel G R M (t0 + (M - M0) / A),
    fun M => t0 + (M - M0) / A + tfall G R M, ?_, ?_⟩
  · intro M hM
    have hMp : 0 < M := lt_of_lt_of_le hM0 hM
    have h0 : 0 ≤ (M - M0) / A := div_nonneg (by linarith) hA.le
    refine ⟨by have := tfall_pos hG hR hMp; linarith, fun t ht =>
      ⟨shell_hasDerivAt _ t ht, shell_obeys_gravity hG hMp _ t ht, ?_⟩⟩
    have hp : 0 < tfall G R M - (t - (t0 + (M - M0) / A)) := by linarith
    have : 0 < (9 * G * M / 2) ^ (1 / 3 : ℝ) *
        (tfall G R M - (t - (t0 + (M - M0) / A))) ^ (-(1 / 3) : ℝ) := by positivity
    simp only [shellVel]; nlinarith
  · intro t _
    have : {M | M0 ≤ M ∧ shell G R M (t0 + (M - M0) / A) t < R} = Ico M0 (M0 + A * (t - t0)) := by
      ext M
      simp only [mem_ofPred_eq, mem_Ico]
      refine and_congr_right fun hM => ?_
      rw [shell_inside_iff hG hR (lt_of_lt_of_le hM0 hM), ← lt_sub_iff_add_lt', div_lt_iff₀ hA]
      constructor <;> intro h <;> linarith
    rw [this, Real.volume_Ico]; congr 1; ring

/-- the set of admitted amplitudes is the whole half line -/
theorem amplitude_set {G R M0 t0 : ℝ} (hG : 0 < G) (hR : 0 < R) (hM0 : 0 < M0) :
    {A | 0 < A ∧ Realised G R M0 t0 A} = Ioi 1 := by
  ext A; exact ⟨fun h => h.1, fun h => ⟨h, every_amplitude_realised hG hR hM0 h⟩⟩

/-- hence no rule "the sector fixes the amplitude to A0" is true -/
theorem no_selected_amplitude {G R M0 t0 : ℝ} (hG : 0 < G) (hR : 0 < R) (hM0 : 0 < M0) :
    ∃ A0, ∀ A, 0 < A → Realised G R M0 t0 A → A = A0 := by
  rintro ⟨A0, h⟩
  have h1 := h 1 one_pos (every_amplitude_realised hG hR hM0 one_pos)
  have h2 := h 2 two_pos (every_amplitude_realised hG hR hM0 two_pos)
  linarith

/-- The same with ANY force law f on the shells, time dependent or not (the law's field, a vacuum term, any added
shift-symmetric term that acts on shells). Premise hφ (well-posedness, assumed, not proved here): through R at any time
T passes a solution, valid until some later end time e M T; hin: it is inside R exactly after T. The shells above are
an instance with f = -G M / r^2. -/
theorem any_force_any_amplitude {f : ℝ → ℝ → ℝ → ℝ} {φ ψ : ℝ → ℝ → ℝ → ℝ} {e : ℝ → ℝ → ℝ} {R M0 t0 A : ℝ}
    (hA : 0 < A)
    (hφ : ∀ M T, M0 ≤ M → T < e M T ∧ ∀ t < e M T,
      HasDerivAt (φ M T) (ψ M T t) t ∧ HasDerivAt (ψ M T) (f M t (φ M T t)) t)
    (hin : ∀ M T t, M0 ≤ M → (φ M T t < R ↔ T < t)) :
    ∃ r v : ℝ → ℝ → ℝ, ∃ tc : ℝ → ℝ,
      (∀ M, M0 ≤ M → t0 < tc M ∧ ∀ t < tc M,
        HasDerivAt (r M) (v M t) t ∧ HasDerivAt (v M) (f M t (r M t)) t) ∧
      ∀ t, t0 ≤ t → volume {M | M0 ≤ M ∧ r M t < R} = ENNReal.ofReal (A * (t - t0) + 1) := by
  refine ⟨fun M => φ M (t0 + (M - M0) / A), fun M => ψ M (t0 + (M - M0) / A),
    fun M => e M (t0 + (M - M0) / A), fun M hM => ⟨?_, (hφ M _ hM).2⟩, ?_⟩
  · have h0 : 0 ≤ (M - M0) / A := div_nonneg (by linarith) hA.le
    have := (hφ M (t0 + (M - M0) / A) hM).1
    linarith
  · intro t _
    have : {M | M0 ≤ M ∧ φ M (t0 + (M - M0) / A) t < R} = Ico M0 (M0 + A * (t - t0)) := by
      ext M
      simp only [mem_ofPred_eq, mem_Ico]
      refine and_congr_right fun hM => ?_
      rw [hin M _ t hM, ← lt_sub_iff_add_lt', div_lt_iff₀ hA]
      constructor <;> intro h <;> linarith
    rw [this, Real.volume_Ico]; congr 1; ring

/-- the premises hφ, hin are satisfiable: the cold shells of P-DUST meet them -/
theorem any_force_premises_hold {G R M0 t0 A : ℝ} (hG : 0 < G) (hR : 0 < R) (hM0 : 0 < M0) (hA : 0 < A) :
    ∃ r v : ℝ → ℝ → ℝ, ∃ tc : ℝ → ℝ,
      (∀ M, M0 ≤ M → t0 < tc M ∧ ∀ t < tc M,
        HasDerivAt (r M) (v M t) t ∧ HasDerivAt (v M) (G * M / (r M t) ^ 2) t) ∧
      ∀ t, t0 ≤ t → volume {M | M0 ≤ M ∧ r M t < R} = ENNReal.ofReal (A * (t - t0)) :=
  any_force_any_amplitude (f := fun M _ x => -(G * M / x ^ 2)) (φ := shell G R) (ψ := shellVel G R)
    (e := fun M T => T + tfall G R M) hA
    (fun M T hM => ⟨by have := tfall_pos hG hR (lt_of_lt_of_le hM0 hM); linarith, fun t ht =>
      ⟨shell_hasDerivAt T t ht, shell_obeys_gravity hG (lt_of_lt_of_le hM0 hM) T t ht⟩⟩)
    (fun M T t hM => shell_inside_iff hG hR (lt_of_lt_of_le hM0 hM) T t)

/-- D1: with one common start, a shell of mass M turns round at any chosen time t for exactly one energy -e. -/
theorem turnaround_time_is_initial_data {G M t : ℝ} (hG : 0 < G) (hM : 0 < M) (ht : 0 < t) :
    ∃! e : ℝ, 0 < e ∧ -Real.pi * G * M / (2 * e) ^ (3 / 2 : ℝ) = t := by
  have hpi := Real.pi_pos
  have hB : 0 < Real.pi * G * M / t := by positivity
  refine ⟨(Real.pi * G * M / t) ^ (2 / 3 : ℝ) / 2, ⟨by positivity, ?_⟩, ?_⟩
  · rw [mul_div_cancel₀ _ (two_ne_zero), ← Real.rpow_mul hB.le]
    norm_num
    field_simp
  · rintro e ⟨he, h⟩
    have h2 : (2 * e) ^ (3 / 2 : ℝ) = Real.pi * G * M / t := by
      have : 0 < (2 * e) ^ (3 / 2 : ℝ) := by positivity
      rw [div_eq_iff this.ne'] at h
      rw [eq_div_iff ht.ne']; linarith
    rw [← h2, ← Real.rpow_mul (by positivity)]; norm_num

/-! ## 3. Sources, surfaces, coefficients -/

/-- a source that does not depend on the charge adds to the free inflow and leaves it free: with source yield s, every
total above s is reached, each by its own inflow amplitude -/
theorem source_does_not_select {s w Qt : ℝ} (hw : 0 < w) (hQ : s < Qt) :
    ∃! A : ℝ, 0 < A ∧ s - A * w = Qt := by
  refine ⟨(Qt - s) / w, ⟨div_pos (by linarith) hw, by field_simp; ring⟩, ?_⟩
  rintro A ⟨_, h⟩
  rw [eq_div_iff hw.ne']; linarith

/-- a term with a free coefficient reaches any target, by exactly one value of the coefficient: that is a fit -/
theorem coefficient_is_a_fit {I Qt : ℝ} (hI : I = 0) : ∃! ε : ℝ, ε * I = Qt :=
  ⟨Qt / I, by field_simp, fun ε h => by rw [eq_div_iff hI]; exact h⟩

/-- A3: the edge condition "(J - Jb) δτ = 0 for every δτ" returns the datum Jb that the surface term holds;
with no surface term (Jb = 0) the flux is zero -/
theorem edge_returns_its_datum (J Jb : ℝ) : (∀ d : ℝ, (J - Jb) * d = 0) ↔ J = 2 * Jb :=
  ⟨fun h => by have := h 1; linarith, fun h d => by rw [h]; ring⟩

/-- B4: the action's cold equation of state p = N^2/(2 c_K) has no sonic point in a point-mass field.
hs: sonic point condition; hB: Bernoulli between far away (at rest, sound speed squared h) and the sonic point. -/
theorem no_sonic_point {GM r cs2 h : ℝ} (hc : 0 < cs2) (hh : 0 ≤ h)
    (hs : 2 * cs2 = GM / r) : (cs2 / 2 + cs2 - GM / r = h) := by
  intro hB; rw [← hs] at hB; linarith

/-- B1: the vacuum mass inside the radius where vacuum push equals gravity is half the enclosed mass -/
theorem vacuum_mass_is_half {ρ M r : ℝ} (hρ : 0 < ρ) (hr : r ^ 3 = 3 * M / (8 * Real.pi * ρ)) :
    ρ * (4 * Real.pi / 3 * r ^ 3) = M / 3 := by
  rw [hr]; have := Real.pi_pos; field_simp; ring

/-- C4: relaxation dQ/dt = -Γ (Q - Qe) forgets the starting charge and ends at Qe -/
theorem relaxation_forgets {Q : ℝ → ℝ} {Γ Qe : ℝ} (hΓ : 0 < Γ)
    (h : ∀ t, HasDerivAt Q (-Γ * (Q t - Qe)) t) : Tendsto Q atTop (𝓝 (Q 0)) := by
  have hd : ∀ t, HasDerivAt (fun s => (Q s - Qe) * Real.exp (Γ * s)) 0 t := by
    intro t
    have he : HasDerivAt (fun s => Real.exp (Γ * s)) (Real.exp (Γ * t) * Γ) t := by
      simpa using ((hasDerivAt_id t).const_mul Γ).exp
    refine (((h t).sub_const Qe).mul he).congr_deriv ?_
    ring
  have hc : ∀ t, (Q t - Qe) * Real.exp (Γ * t) = Q 0 - Qe := by
    intro t
    have := is_const_of_deriv_eq_zero (fun x => (hd x).differentiableAt) (fun x => (hd x).deriv) t 0
    simpa using this
  have hQ : Q = fun t => Qe + (Q 0 - Qe) * Real.exp (-(Γ * t)) := by
    funext t; rw [← hc t, mul_assoc, ← Real.exp_add]; simp
  rw [hQ]
  have h1 : Tendsto (fun t => Real.exp (-(Γ * t))) atTop (𝓝 0) :=
    Real.tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_id.const_mul_atTop hΓ)
  simpa using (h1.const_mul (Q 0 - Qe)).const_add Qe

/-! ## 4. The law's charge, and the constraint that does fix the amplitude -/

/-- the law's bound charge per unit baryon mass at y = g_N / a0 -/
noncomputable def Claw (y : ℝ) : ℝ := Real.sqrt (1 / 4 + 1 / y) - 1 / 2

/-- P-LAW: g = (1 + Claw y) g_N solves g^2 / (a0 + g) = g_N -/
theorem Claw_solves_law {gN a0 : ℝ} (hg : 0 < gN) (ha : 0 < a0) :
    ((1 + Claw (gN / a0)) * gN) ^ 2 / (a0 + (1 + Claw (gN / a0)) * gN) = 2 * gN := by
  set s := Real.sqrt (1 / 4 + 1 / (gN / a0)) with hs
  have h0 : 0 ≤ s := Real.sqrt_nonneg _
  have h2 : s ^ 2 = 1 / 4 + a0 / gN := by
    rw [hs, Real.sq_sqrt (by positivity), one_div_div]
  have hC : 1 + Claw (gN / a0) = s + 1 / 2 := by unfold Claw; rw [← hs]; ring
  rw [hC, div_eq_iff (by positivity)]
  have h3 : s ^ 2 * gN = gN / 4 + a0 := by rw [h2]; field_simp
  nlinarith [h3]

theorem Claw_strictAnti {y1 y2 : ℝ} (h1 : 0 < y1) (h : y1 < y2) : Claw y1 < Claw y2 := by
  unfold Claw
  have : 1 / y2 < 1 / y1 := one_div_lt_one_div_of_lt h1 h
  have := Real.sqrt_lt_sqrt (by have : 0 < y2 := h1.trans h; positivity) (by linarith : 1 / 4 + 1 / y2 < 1 / 4 + 1 / y1)
  linarith

/-- A5, A6, A8, D4: no constant charge-to-baryon ratio serves two systems with different g_N(R_3)/a0 -/
theorem no_constant_ratio {y1 y2 : ℝ} (h1 : 0 < y1) (h : y1 < y2) : ∃ k, Claw y1 = k ∧ Claw y2 = k := by
  rintro ⟨k, a, b⟩; have := Claw_strictAnti h1 h; linarith

/-- B7, C1: IF P-TIE holds at all times and the charge is conserved (no source), THEN the inflow over the age is fixed:
it is the change of the law's own charge. No window and no new constant enter. -/
theorem tie_fixes_flux {Q F C : ℝ → ℝ} {t0 t1 : ℝ} (hEL : ∀ t, HasDerivAt Q (0 - F t) t) (hF : Continuous F)
    (hTIE : ∀ t, Q t = C t) : -(∫ t in t0..t1, F t) = C t1 + C t0 := by
  have := charge_balance (t0 := t0) (t1 := t1) hEL continuous_const hF
  simp only [intervalIntegral.integral_zero, zero_sub] at this
  rw [← this, hTIE, hTIE]

/-- the same at each instant: inflow rate = growth rate of the law's charge; no growth, no flow -/
theorem tie_fixes_rate {Q F C : ℝ → ℝ} {t C' : ℝ} (hEL : HasDerivAt Q (0 - F t) t)
    (hTIE : ∀ t, Q t = C t) (hC : HasDerivAt C C' t) : F t = C' := by
  have : Q = C := funext hTIE
  rw [this] at hEL
  have := hEL.unique hC; linarith

/-- but P-TIE at one time is the statement D_3 = 1 itself: the premise is the gate's own target -/
theorem tie_is_the_target {Q C : ℝ} (hC : 0 < C) : Q = C ↔ Q / C = 2 := by
  rw [div_eq_one_iff_eq hC.ne']

/-! ## 5. The second clause -/

/-- charge budget: a region that brought baryon mass B with cosmic share X can hold C Mb inside R_3 iff B ≥ (C/X) Mb -/
theorem second_clause_iff {X C Mb B : ℝ} (hX : 0 < X) (hC : 0 < C) (hMb : 0 < Mb) :
    (∃ Q, 0 ≤ Q ∧ Q ≤ X * B ∧ 1 ≤ Q / (C * Mb)) ↔ X / C * Mb ≤ B := by
  have hCM : 0 < C * Mb := mul_pos hC hMb
  constructor
  · rintro ⟨Q, _, h1, h2⟩
    rw [le_div_iff₀ hCM] at h2
    rw [div_mul_eq_mul_div, div_le_iff₀ hX]; linarith
  · intro h
    rw [div_mul_eq_mul_div, div_le_iff₀ hX] at h
    exact ⟨C * Mb, hCM.le, by linarith, by rw [div_self hCM.ne']⟩

/-- closed region (all baryons still counted, B = Mb): out of reach, canonical and alt separately -/
theorem closed_region_cannot {Mb : ℝ} (hMb : 0 < Mb) :
    (¬ ∃ Q, 0 ≤ Q ∧ Q ≤ 5.41 * Mb ∧ 1 ≤ Q / (8.9683 * Mb)) ∧
    (∃ Q, 0 ≤ Q ∧ Q ≤ 5.41 * Mb ∧ 1 ≤ Q / (9.8998 * Mb)) := by
  constructor
  · rw [second_clause_iff (by norm_num) (by norm_num) hMb]; intro h; norm_num at h; nlinarith
  · rw [second_clause_iff (by norm_num) (by norm_num) hMb]; intro h; norm_num at h; nlinarith

/-- the record's own region brought 59.486124 / 59.502850 Mb of charge: the budget is enough on both footings -/
theorem record_region_can {Mb : ℝ} (hMb : 0 < Mb) :
    (∃ Q, 0 ≤ Q ∧ Q ≤ 5.9486124 * Mb ∧ 1 ≤ Q / (8.9683 * Mb)) ∧
    (∃ Q, 0 ≤ Q ∧ Q ≤ 59.502850 * Mb ∧ 1 ≤ Q / (9.8998 * Mb)) := by
  constructor
  · exact ⟨8.9683 * Mb, by positivity, by nlinarith, by rw [div_self (by positivity)]⟩
  · exact ⟨9.8998 * Mb, by positivity, by nlinarith, by rw [div_self (by positivity)]⟩

end SHO6

#print axioms SHO6.shift_gives_no_source
#print axioms SHO6.charge_balance
#print axioms SHO6.tfall_pos
#print axioms SHO6.shell_at_crossing
#print axioms SHO6.shell_inside_iff
#print axioms SHO6.shell_hasDerivAt
#print axioms SHO6.shell_obeys_gravity
#print axioms SHO6.every_amplitude_realised
#print axioms SHO6.amplitude_set
#print axioms SHO6.no_selected_amplitude
#print axioms SHO6.any_force_any_amplitude
#print axioms SHO6.any_force_premises_hold
#print axioms SHO6.turnaround_time_is_initial_data
#print axioms SHO6.source_does_not_select
#print axioms SHO6.coefficient_is_a_fit
#print axioms SHO6.edge_returns_its_datum
#print axioms SHO6.no_sonic_point
#print axioms SHO6.vacuum_mass_is_half
#print axioms SHO6.relaxation_forgets
#print axioms SHO6.Claw_solves_law
#print axioms SHO6.Claw_strictAnti
#print axioms SHO6.no_constant_ratio
#print axioms SHO6.tie_fixes_flux
#print axioms SHO6.tie_fixes_rate
#print axioms SHO6.tie_is_the_target
#print axioms SHO6.second_clause_iff
#print axioms SHO6.closed_region_cannot
#print axioms SHO6.record_region_can
