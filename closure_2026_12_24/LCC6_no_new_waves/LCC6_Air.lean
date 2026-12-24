import LCC6_Sky
import LCC5_W1
/-! The equations of N1 are these plain equations, for every ripple without push. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {T : Opens ℝ} {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} {R : Small k}

lemma inv_cd (hh : Home w M m f T a nu mu) : ∀ s ∈ T, ContDiffAt ℝ ∞ (fun t => (a t)⁻¹) s := fun s hs => (hh.smooth s hs).inv (hh.pos s hs).ne'
lemma hub_cd (hh : Home w M m f T a nu mu) : ∀ s ∈ T, ContDiffAt ℝ ∞ (hub a) s := fun s hs => (cd_deriv (hh.smooth s hs)).div (hh.smooth s hs) (hh.pos s hs).ne'

/-- the universe of the theory as a Sky -/
noncomputable def sky (hh : Home w M m f T a nu mu) : Sky k T := ⟨tm a hh.smooth, tm (fun t => (a t)⁻¹) (inv_cd hh), tm (hub a) (hub_cd hh), w.lam, fun j => 4 * Real.pi * w.c.G * M j, fun j => m j * f j, m⟩

lemma tm_same {φ ψ : ℝ → ℝ} (h1 : ∀ s ∈ T, ContDiffAt ℝ ∞ φ s) (h2 : ∀ s ∈ T, ContDiffAt ℝ ∞ ψ s) (h : ∀ s ∈ T, φ s = ψ s) : tm φ h1 = tm ψ h2 := mk_same _ _ fun e he => h _ he

lemma sky_ok (hh : Home w M m f T a nu mu) : (sky hh).Ok := by
  have G0 : Smooth (k := k) (T : Set ℝ) (⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩ : Ripple k) := by
    refine ⟨fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const,
      fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ _ => contDiffAt_const, fun I _ _ => ⟨0, fun j e _ => by simp⟩⟩
  have h := hh.set1 G0
  refine ⟨fun i => d_tm i hh.smooth, fun i => d_tm i (inv_cd hh), fun i => d_tm i (hub_cd hh), S.ext' fun e he => ?_, S.ext' fun e he => ?_, S.ext' fun e he => ?_, S.ext' fun e he => ?_⟩
  all_goals have p := hh.pos _ he; have da := ((hh.smooth _ he).differentiableAt (by simp)).hasDerivAt
  · simp only [sky, map_mul, ev_tm, map_one]; field_simp
  · simp only [sky, d0_tm, map_mul, ev_tm, hub]; field_simp
  · have e1 : HasDerivAt (fun t => (a t)⁻¹) (-deriv a (e 0) / a (e 0) ^ 2) (e 0) := da.fun_inv p.ne'
    simp only [sky, d0_tm, map_mul, map_neg, ev_tm, hub, e1.deriv]; field_simp
  · obtain ⟨-, g2, -⟩ := ground h he
    obtain ⟨-, -, -, -, t5, -⟩ := clocks h he
    simp only [sky, d0_tm, map_smul, map_neg, map_pow, ev_tm, smul_eq_mul, t5.deriv, ← Finset.mul_sum]
    rw [show (1 + 3 * w.lam / 2) * (deriv (deriv a) (e 0) / a (e 0) - deriv a (e 0) ^ 2 / a (e 0) ^ 2) = _ from g2]
    field_simp

/-- the ripple as a Rip -/
noncomputable def rip' (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) R) : Rip k T where
  tk := mk (tick R) fun e he => tick_cd hR he
  dr i := mk (drag R i) fun e he => hR.h 0 i.succ e he
  sw := mk (swell a R) fun e he => swell_cd hh.smooth hh.pos hR he
  sk i j := mk (skew a R i j) fun e he => skew_cd hh.smooth hh.pos hR he i j
  v j i := mk (fun e => R.v j e i) fun e he => at_coord (hR.v j e he) i
  n := mk R.nu hR.nu
  m := mk R.mu hR.mu
  P i := mk (fun e => R.P e i) fun e he => at_coord (hR.P e he) i
  Q i := mk (fun e => R.Q e i) fun e he => at_coord (hR.Q e he) i
  Z i := mk (fun e => R.Z e i) fun e he => at_coord (hR.Z e he) i
  X i := mk (fun e => R.Xi e i) fun e he => at_coord (hR.Xi e he) i

/-- a member equal to a function has its slopes -/
lemma ev_slope {F : S T} {G : Event → ℝ} (h : ∀ e (he : e 0 ∈ T), ev e he F = G e) (c : Fin 4) : ∀ e (he : e 0 ∈ T), ev e he (d c F) = D c G e := fun e he => by
  rw [ev_d]; exact D_near ((nearT he).mono fun z hz => by rw [← ev_fill F hz, h z hz]) c
lemma ev_lap {F : S T} {G : Event → ℝ} (h : ∀ e (he : e 0 ∈ T), ev e he F = G e) : ∀ e (he : e 0 ∈ T), ev e he (lp' F) = lap G e := fun e he => by
  rw [← lp_eq]; simp only [lp, lap, map_sum]
  exact Finset.sum_congr rfl fun i _ => ev_slope (ev_slope h i.succ) i.succ e he
lemma ev_dive {X : Fin 3 → S T} {G : Fin 3 → Event → ℝ} (h : ∀ i e (he : e 0 ∈ T), ev e he (X i) = G i e) : ∀ e (he : e 0 ∈ T), ev e he (dv X) = dive G e := fun e he => by
  simp only [dv, dive, map_sum]; exact Finset.sum_congr rfl fun i _ => ev_slope (h i) i.succ e he

section
variable (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) R)
lemma v_tk (e : Event) (he : e 0 ∈ T) : ev e he (rip' hh hR).tk = tick R e := rfl
lemma v_dr (i : Fin 3) (e : Event) (he : e 0 ∈ T) : ev e he ((rip' hh hR).dr i) = drag R i e := rfl
lemma v_sw (e : Event) (he : e 0 ∈ T) : ev e he (rip' hh hR).sw = swell a R e := rfl
lemma v_sk (i j : Fin 3) (e : Event) (he : e 0 ∈ T) : ev e he ((rip' hh hR).sk i j) = skew a R i j e := rfl
lemma v_ts (e : Event) (he : e 0 ∈ T) : ev e he ((rip' hh hR).tk + (rip' hh hR).sw) = tick R e + swell a R e := rfl
lemma v_v (j : Fin k) (e : Event) (he : e 0 ∈ T) : ev e he (dv ((rip' hh hR).v j)) = div (R.v j) e := ev_dive (G := fun i e => R.v j e i) (fun _ _ _ => rfl) e he
lemma v_A (e : Event) (he : e 0 ∈ T) : ev e he (sky hh).A = a (e 0) := rfl
lemma v_I (e : Event) (he : e 0 ∈ T) : ev e he (sky hh).I = (a (e 0))⁻¹ := rfl
lemma v_H (e : Event) (he : e 0 ∈ T) : ev e he (sky hh).H = hub a (e 0) := rfl
lemma v_cb (i : Fin 3) : ∀ (e : Event) (he : e 0 ∈ T), ev e he ((rip' hh hR).cb i) = comb a R i e := ev_dive fun l => v_sk hh hR l i
lemma v_hl (i : Fin 3) (e : Event) (he : e 0 ∈ T) : ev e he ((rip' hh hR).hl (sky hh) i) = haul a R i e := by
  unfold Rip.hl haul; rw [map_add, map_mul, ev_slope (v_dr hh hR i), v_H, v_dr]
lemma v_fl (j : Fin k) (i : Fin 3) (e : Event) (he : e 0 ∈ T) : ev e he ((rip' hh hR).fl (sky hh) j i) = flow a R j i e := by
  unfold Rip.fl flow; rw [map_add, map_mul, map_pow, ev_slope (G := fun z => R.v j z i) (fun _ _ => rfl), v_A]; rfl
lemma v_sp (e : Event) (he : e 0 ∈ T) : ev e he ((rip' hh hR).sp (sky hh)) = spin w.lam a R e := by
  unfold Rip.sp spin; rw [map_sub, map_smul, map_smul, map_sub, map_mul, map_mul, map_pow, ev_slope (v_sw hh hR), ev_dive (v_dr hh hR), v_H, v_I, v_tk]
  simp only [smul_eq_mul, sky]; ring
lemma v_ch (i j : Fin 3) (e : Event) (he : e 0 ∈ T) : ev e he (Rip.ch (sky hh) ((rip' hh hR).sk i j)) = chime a (skew a R i j) e := by
  unfold Rip.ch chime; rw [map_sub, map_add, map_smul, map_mul, map_mul, map_pow, ev_slope (ev_slope (v_sk hh hR i j) 0), ev_slope (v_sk hh hR i j), ev_lap (v_sk hh hR i j), v_H, v_I]
  simp only [smul_eq_mul]; ring
lemma v_bk (hy : ∀ e, e 0 ∈ T → R.y e = 0 ∧ R.kap e = 0) (e : Event) (he : e 0 ∈ T) : ev e he ((rip' hh hR).bk (sky hh)) = bulk w M a nu mu R e := by
  unfold Rip.bk bulk; rw [map_add, map_add, map_smul, map_smul, map_mul, map_mul, map_pow, ev_slope (v_sp hh hR), v_sp, v_H, v_I, v_tk, (hy e he).1, (hy e he).2]
  simp only [smul_eq_mul, sky, ← Finset.mul_sum]; ring
lemma v_spc (hy : ∀ e, e 0 ∈ T → R.y e = 0 ∧ R.kap e = 0) (i j : Fin 3) (e : Event) (he : e 0 ∈ T) : ev e he ((rip' hh hR).spc (sky hh) i j) =
    D i.succ (D j.succ fun z => tick R z + swell a R z) e + (D i.succ (haul a R j) e + D j.succ (haul a R i) e) / 2
      - a (e 0) ^ 2 * chime a (skew a R i j) e / 2 - (D i.succ (comb a R j) e + D j.succ (comb a R i) e) / 2
      + (if i = j then a (e 0) ^ 2 * bulk w M a nu mu R e - lap (fun z => tick R z + swell a R z) e - dive (haul a R) e + dive (comb a R) e / 2 else 0) := by
  unfold Rip.spc
  simp only [map_add, map_sub, map_smul, map_mul, map_pow, smul_eq_mul, apply_ite (ev e he), map_zero]
  rw [ev_slope (v_hl hh hR j), ev_slope (v_hl hh hR i), v_ch, ev_slope (v_cb hh hR j), ev_slope (v_cb hh hR i), v_bk hh hR hy, ev_dive (v_hl hh hR), ev_dive (v_cb hh hR), v_A,
    ← ev_slope (ev_slope (v_ts hh hR) j.succ) i.succ e he, ← ev_lap (v_ts hh hR) e he]
  simp only [map_add]
  split_ifs <;> ring

/-- the same equations -/
theorem eqs_iff (hy : ∀ e, e 0 ∈ T → R.y e = 0 ∧ R.kap e = 0) : Follows w M m f T a nu mu R ↔ (rip' hh hR).Eqs (sky hh) := by
  have nu0 := hh.ex.nu
  have mu0 := hh.ex.mu
  have dZ : ∀ e (he : e 0 ∈ T), D 0 (fun _ : Event => (0 : ℝ)) e = 0 := fun e _ => by simp [D]
  have q : ∀ (c : Fin 4) {F : Event → ℝ} (e : Event), e 0 ∈ T → (∀ e, e 0 ∈ T → F e = 0) → D c F e = 0 := fun c F e he h0 => by
    have : D c F e = D c (fun _ => (0 : ℝ)) e := D_near ((nearT he).mono fun z hz => h0 z hz) c
    rw [this]; simp [D]
  constructor
  · intro O
    refine ⟨S.ext' fun e he => ?_, fun i => S.ext' fun e he => ?_, fun i j => S.ext' fun e he => ?_, fun j i => S.ext' fun e he => ?_, fun i => ⟨S.ext' fun e he => ?_, S.ext' fun e he => ?_⟩, ⟨S.ext' fun e he => ?_, S.ext' fun e he => ?_⟩, S.ext' fun e he => ?_, S.ext' fun e he => ?_⟩
    · have z := O.clock e he
      simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_sum, map_zero, smul_eq_mul]
      rw [ev_slope (v_sw hh hR), v_H, v_I, v_tk, v_sw, ev_dive (v_dr hh hR), ev_lap (v_sw hh hR), ev_dive (v_cb hh hR)]
      simp only [v_v]
      have s : ∑ j, (sky hh).g j * ((a (e 0))⁻¹ ^ 3 * (div (R.v j) e + 3 * swell a R e)) = 4 * Real.pi * w.c.G * (∑ j, M j * (div (R.v j) e + 3 * swell a R e)) / a (e 0) ^ 3 := by
        rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by simp only [sky]; ring
      rw [s]; simp only [sky]; linear_combination z
    · have z := O.shift e he i
      simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_sum, smul_eq_mul]
      rw [ev_slope (v_sp hh hR), v_I, ev_lap (v_dr hh hR i), ev_slope (ev_dive (v_dr hh hR)), ev_slope (v_cb hh hR i)]
      simp only [v_fl]
      have s : ∑ j, 2 * (sky hh).g j * ((a (e 0))⁻¹ ^ 3 * flow a R j i e) = 8 * Real.pi * w.c.G * (∑ j, M j * flow a R j i e) / a (e 0) ^ 3 := by
        rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by simp only [sky]; ring
      rw [s]; linear_combination z
    · rw [v_spc hh hR hy, map_zero]; exact O.space e he i j
    · rw [map_neg, ev_slope (v_fl hh hR j i), ev_slope (v_tk hh hR)]; exact O.bits e he j i
    · exact (ev_slope (G := R.nu) (fun _ _ => rfl) i.succ e he).trans (O.even e he i).1
    · exact (ev_slope (G := R.mu) (fun _ _ => rfl) i.succ e he).trans (O.even e he i).2
    · exact ((ev_dive (G := fun i e => R.Z e i) (fun _ _ _ => rfl) e he).trans (O.holds e he).1.symm).trans (hy e he).1
    · exact ((ev_dive (G := fun i e => R.Xi e i) (fun _ _ _ => rfl) e he).trans (O.holds e he).2.symm).trans (hy e he).2
    · rw [show ev e he (dv (rip' hh hR).P) = div R.P e from ev_dive (G := fun i e => R.P e i) (fun _ _ _ => rfl) e he, O.flux e he, nu0 _ he]
      simp only [map_add, map_smul, map_mul, map_pow, map_sum, smul_eq_mul, v_v, v_sw, sky, ev_tm, Finset.sum_div]
      congr 1
      · rw [show ev e he (rip' hh hR).n = R.nu e from rfl, ← Finset.sum_div]; ring
      · exact Finset.sum_congr rfl fun j _ => by ring
    · rw [show ev e he (dv (rip' hh hR).Q) = div R.Q e from ev_dive (G := fun i e => R.Q e i) (fun _ _ _ => rfl) e he, O.charge e he, mu0 _ he]
      simp only [map_add, map_smul, map_mul, map_pow, map_sum, smul_eq_mul, v_v, v_sw, sky, ev_tm, Finset.sum_div]
      congr 1
      · rw [show ev e he (rip' hh hR).m = R.mu e from rfl, ← Finset.sum_div]; ring
      · exact Finset.sum_congr rfl fun j _ => by ring
  · intro O
    refine { clock := fun e he => ?_, shift := fun e he i => ?_, space := fun e he i j => ?_, bits := fun e he j i => ?_, no_push := fun e he i => ⟨q _ e he fun e he => (hy e he).1, q _ e he fun e he => (hy e he).2⟩,
             even := fun e he i => ⟨?_, ?_⟩, holds := fun e he => ⟨?_, ?_⟩, flux := fun e he => ?_, charge := fun e he => ?_ }
    · have z := congrArg (ev e he) O.clock
      simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_sum, map_zero, smul_eq_mul] at z
      rw [ev_slope (v_sw hh hR), v_H, v_I, v_tk, v_sw, ev_dive (v_dr hh hR), ev_lap (v_sw hh hR), ev_dive (v_cb hh hR)] at z
      simp only [v_v] at z
      have s : ∑ j, (sky hh).g j * ((a (e 0))⁻¹ ^ 3 * (div (R.v j) e + 3 * swell a R e)) = 4 * Real.pi * w.c.G * (∑ j, M j * (div (R.v j) e + 3 * swell a R e)) / a (e 0) ^ 3 := by
        rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by simp only [sky]; ring
      rw [s] at z; simp only [sky] at z; linear_combination z
    · have z := congrArg (ev e he) (O.shift i)
      simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_sum, smul_eq_mul] at z
      rw [ev_slope (v_sp hh hR), v_I, ev_lap (v_dr hh hR i), ev_slope (ev_dive (v_dr hh hR)), ev_slope (v_cb hh hR i)] at z
      simp only [v_fl] at z
      have s : ∑ j, 2 * (sky hh).g j * ((a (e 0))⁻¹ ^ 3 * flow a R j i e) = 8 * Real.pi * w.c.G * (∑ j, M j * flow a R j i e) / a (e 0) ^ 3 := by
        rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by simp only [sky]; ring
      rw [s] at z; linear_combination z
    · rw [← v_spc hh hR hy i j e he, O.space i j, map_zero]
    · have z := congrArg (ev e he) (O.bits j i)
      rwa [map_neg, ev_slope (v_fl hh hR j i) 0 e he, ev_slope (v_tk hh hR) i.succ e he] at z
    · have z := congrArg (ev e he) (O.even i).1
      rwa [show ev e he (d i.succ (rip' hh hR).n) = D i.succ R.nu e from ev_slope (G := R.nu) (fun _ _ => rfl) i.succ e he, map_zero] at z
    · have z := congrArg (ev e he) (O.even i).2
      rwa [show ev e he (d i.succ (rip' hh hR).m) = D i.succ R.mu e from ev_slope (G := R.mu) (fun _ _ => rfl) i.succ e he, map_zero] at z
    · have z := congrArg (ev e he) O.holds.1
      rw [show ev e he (dv (rip' hh hR).Z) = div R.Z e from ev_dive (G := fun i e => R.Z e i) (fun _ _ _ => rfl) e he, map_zero] at z
      rw [z, (hy e he).1]
    · have z := congrArg (ev e he) O.holds.2
      rw [show ev e he (dv (rip' hh hR).X) = div R.Xi e from ev_dive (G := fun i e => R.Xi e i) (fun _ _ _ => rfl) e he, map_zero] at z
      rw [z, (hy e he).2]
    · have z := congrArg (ev e he) O.flux
      rw [show ev e he (dv (rip' hh hR).P) = div R.P e from ev_dive (G := fun i e => R.P e i) (fun _ _ _ => rfl) e he] at z
      rw [z, nu0 _ he]
      simp only [map_add, map_smul, map_mul, map_pow, map_sum, smul_eq_mul, v_v, v_sw, sky, ev_tm, Finset.sum_div]
      congr 1
      · rw [show ev e he (rip' hh hR).n = R.nu e from rfl, ← Finset.sum_div]; ring
      · exact Finset.sum_congr rfl fun j _ => by ring
    · have z := congrArg (ev e he) O.charge
      rw [show ev e he (dv (rip' hh hR).Q) = div R.Q e from ev_dive (G := fun i e => R.Q e i) (fun _ _ _ => rfl) e he] at z
      rw [z, mu0 _ he]
      simp only [map_add, map_smul, map_mul, map_pow, map_sum, smul_eq_mul, v_v, v_sw, sky, ev_tm, Finset.sum_div]
      congr 1
      · rw [show ev e he (rip' hh hR).m = R.mu e from rfl, ← Finset.sum_div]; ring
      · exact Finset.sum_congr rfl fun j _ => by ring
end
end
end LCC6
