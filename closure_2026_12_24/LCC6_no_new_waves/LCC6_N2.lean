import LCC6_Names2
import LCC6_Air
import LCC6_N1
/-! N2: names cost nothing. And what `Only` says, in the plain algebra. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {T : Opens ℝ} {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {xi : Event → Space} {ze : Event → ℝ} {gam : Event → Fin 3 → Fin 3 → ℝ}

noncomputable def sx (hF : Fair (T : Set ℝ) xi ze) (i : Fin 3) : S T := mk (fun e => xi e i) fun e he => at_coord (hF e he).1 i
noncomputable def sz (hF : Fair (T : Set ℝ) xi ze) : S T := mk ze fun e he => (hF e he).2
noncomputable def sgam (hC : Cross (T : Set ℝ) gam) (i j : Fin 3) : S T := mk (fun e => gam e i j) (hC.smooth i j)

lemma flatw (hC : Cross (T : Set ℝ) gam) : Flatw (sgam hC) := by
  refine ⟨fun i j => S.ext' fun e he => hC.symm e he i j, S.ext' fun e he => ?_, fun j => S.ext' fun e he => ?_⟩
  · rw [map_sum, map_zero]; exact hC.trace e he
  · rw [ev_dive (G := fun i e => gam e i j) (fun _ _ _ => rfl) e he, map_zero]; exact hC.even e he j

/-- `Only` in the plain algebra -/
structure OnlyS (u : Sky k T) (X : Fin 3 → S T) (Z : S T) (g : Fin 3 → Fin 3 → S T) (r : Rip k T) : Prop where
  N : Named u X Z g r
  ride : ∀ j i, d 0 (r.v j i + X i) = 0
  sheet : ∀ j, dv (r.v j) + dv X = 0
  even : ∀ i : Fin 3, d i.succ r.n = 0 ∧ d i.succ r.m = 0
  holds : dv r.Z = 0 ∧ dv r.X = 0
  fP : dv r.P = r.n + (3 * ∑ j, u.c j) • (u.I ^ 3 * (u.H * Z))
  fQ : dv r.Q = r.m + (3 * ∑ j, u.c' j) • (u.I ^ 3 * (u.H * Z))

lemma thin (hh : Home w M m f T a nu mu) {n : ℝ → ℝ} {c : ℝ} (hn : ∀ t ∈ (T : Set ℝ), n t = c / a t ^ 3) {t : ℝ} (ht : t ∈ (T : Set ℝ)) : deriv n t = -(3 * c * ((a t)⁻¹ ^ 3 * hub a t)) := by
  have p := hh.pos t ht
  have da := ((hh.smooth t ht).differentiableAt (by simp)).hasDerivAt
  have e : n =ᶠ[𝓝 t] fun s => c * (a s ^ 3)⁻¹ := by filter_upwards [T.isOpen.mem_nhds ht] with s hs using by rw [hn s hs, div_eq_mul_inv]
  have e1 : HasDerivAt (fun s => c * (a s ^ 3)⁻¹) _ t := ((da.fun_pow 3).fun_inv (by positivity)).const_mul c
  rw [e.deriv_eq, e1.deriv]; unfold hub; field_simp; push_cast; ring

variable (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) R) (hF : Fair (T : Set ℝ) xi ze) (hC : Cross (T : Set ℝ) gam)

lemma v_dx (e : Event) (he : e 0 ∈ T) : ev e he (dv (sx hF)) = div xi e := ev_dive (G := fun i e => xi e i) (fun _ _ _ => rfl) e he
lemma v_X (i : Fin 3) (c : Fin 4) (e : Event) (he : e 0 ∈ T) : ev e he (d c (sx hF i)) = D c (fun z => xi z i) e := ev_slope (G := fun z => xi z i) (fun _ _ => rfl) c e he
lemma v_Z (c : Fin 4) (e : Event) (he : e 0 ∈ T) : ev e he (d c (sz hF)) = D c ze e := ev_slope (G := ze) (fun _ _ => rfl) c e he

/-- the metric's part -/
lemma named_iff : (∀ e, e 0 ∈ (T : Set ℝ) → R.h e = tilt a gam e + name a xi ze e) ↔ Named (sky hh) (sx hF) (sz hF) (sgam hC) (rip' hh hR) := by
  constructor
  · intro H
    have a00 : ∀ e, e 0 ∈ T → R.h e 0 0 = -(2 * D 0 ze e) := fun e he => by rw [H e he, Matrix.add_apply]; exact zero_add _
    have a01 : ∀ e, e 0 ∈ T → ∀ i : Fin 3, R.h e 0 i.succ = a (e 0) ^ 2 * D 0 (fun z => xi z i) e - D i.succ ze e := fun e he i => by rw [H e he, Matrix.add_apply]; exact zero_add _
    have a11 : ∀ e, e 0 ∈ T → ∀ i j : Fin 3, R.h e i.succ j.succ = a (e 0) ^ 2 * gam e i j + (a (e 0) ^ 2 * (D i.succ (fun z => xi z j) e + D j.succ (fun z => xi z i) e) + if i = j then 2 * a (e 0) * deriv a (e 0) * ze e else 0) := fun e he i j => by
      rw [H e he, Matrix.add_apply]; rfl
    have sw : ∀ e, e 0 ∈ T → swell a R e = 1 / 3 * div xi e + hub a (e 0) * ze e := fun e he => by
      have p := hh.pos _ he
      have t := hC.trace e he
      unfold swell; simp only [a11 e he, ite_true, Fin.sum_univ_three] at t ⊢
      unfold div hub; rw [Fin.sum_univ_three]; field_simp; linear_combination 3 * a (e 0) * t
    refine ⟨S.ext' fun e he => ?_, fun i => S.ext' fun e he => ?_, S.ext' fun e he => ?_, fun i j => S.ext' fun e he => ?_⟩
    · rw [v_Z, v_tk]; unfold tick; rw [a00 e he]; ring
    · rw [map_sub, map_mul, map_pow, v_X, v_Z, v_dr, v_A]; exact a01 e he i
    · rw [map_add, map_smul, map_mul, v_dx, v_H, v_sw, smul_eq_mul]; exact sw e he
    · have p := hh.pos _ he
      rw [map_sub, map_add, map_add, v_X, v_X, v_sk, apply_ite (ev e he), map_smul, v_dx, map_zero, smul_eq_mul]
      change _ = gam e i j + _ + _ - _
      unfold skew; rw [a11 e he, sw e he]; unfold hub
      split_ifs <;> (field_simp; ring)
  · intro N e he
    have p := hh.pos _ he
    have h1 := congrArg (ev e he) N.tk
    have h2 := fun i => congrArg (ev e he) (N.dr i)
    have h3 := congrArg (ev e he) N.sw
    have h4 := fun i j => congrArg (ev e he) (N.sk i j)
    rw [v_Z, v_tk] at h1
    simp only [map_sub, map_mul, map_pow, v_X, v_Z, v_dr, v_A] at h2
    rw [map_add, map_smul, map_mul, v_dx, v_H, v_sw, smul_eq_mul] at h3
    have h3' : swell a R e = 1 / 3 * div xi e + hub a (e 0) * ze e := h3
    have h4' : ∀ i j, skew a R i j e = gam e i j + D i.succ (fun z => xi z j) e + D j.succ (fun z => xi z i) e - if i = j then 2 / 3 * div xi e else 0 := fun i j => by
      have := h4 i j
      rw [map_sub, map_add, map_add, v_X, v_X, v_sk, apply_ite (ev e he), map_smul, v_dx, map_zero, smul_eq_mul] at this
      exact this
    have s01 : ∀ i : Fin 3, R.h e 0 i.succ = a (e 0) ^ 2 * D 0 (fun z => xi z i) e - D i.succ ze e := h2
    ext i j
    rw [Matrix.add_apply]
    refine Fin.cases ?_ (fun i => ?_) i
    · refine Fin.cases ?_ (fun j => ?_) j
      · change _ = (0 : ℝ) + -(2 * D 0 ze e); rw [← h1]; unfold tick; ring
      · change _ = (0 : ℝ) + (a (e 0) ^ 2 * D 0 (fun z => xi z j) e - D j.succ ze e); rw [s01, zero_add]
    · refine Fin.cases ?_ (fun j => ?_) j
      · change _ = (0 : ℝ) + (a (e 0) ^ 2 * D 0 (fun z => xi z i) e - D i.succ ze e); rw [hR.symm e he, s01, zero_add]
      · change _ = a (e 0) ^ 2 * gam e i j + (a (e 0) ^ 2 * (D i.succ (fun z => xi z j) e + D j.succ (fun z => xi z i) e) + if i = j then 2 * a (e 0) * deriv a (e 0) * ze e else 0)
        rw [part_s hh.pos he, h4', h3']; unfold hub
        split_ifs <;> (field_simp; ring)

theorem only_iff (hy : ∀ e, e 0 ∈ (T : Set ℝ) → R.y e = 0 ∧ R.kap e = 0) : Only T a nu mu xi ze gam R ↔ OnlyS (sky hh) (sx hF) (sz hF) (sgam hC) (rip' hh hR) := by
  have r1 : ∀ j i e (he : e 0 ∈ T), ev e he (d 0 ((rip' hh hR).v j i + sx hF i)) = D 0 (fun z => R.v j z i + xi z i) e := fun j i => ev_slope (G := fun z => R.v j z i + xi z i) (fun _ _ => rfl) 0
  have r2 : ∀ j e (he : e 0 ∈ T), ev e he (dv ((rip' hh hR).v j) + dv (sx hF)) = div (R.v j) e + div xi e := fun j e he => by rw [map_add, v_v, v_dx]
  have r3 : ∀ i : Fin 3, ∀ e (he : e 0 ∈ T), ev e he (d i.succ (rip' hh hR).n) = D i.succ R.nu e := fun i => ev_slope (G := R.nu) (fun _ _ => rfl) i.succ
  have r4 : ∀ i : Fin 3, ∀ e (he : e 0 ∈ T), ev e he (d i.succ (rip' hh hR).m) = D i.succ R.mu e := fun i => ev_slope (G := R.mu) (fun _ _ => rfl) i.succ
  have r5 : ∀ e (he : e 0 ∈ T), ev e he (dv (rip' hh hR).Z) = div R.Z e := ev_dive (G := fun i e => R.Z e i) fun _ _ _ => rfl
  have r6 : ∀ e (he : e 0 ∈ T), ev e he (dv (rip' hh hR).X) = div R.Xi e := ev_dive (G := fun i e => R.Xi e i) fun _ _ _ => rfl
  have r7 : ∀ e (he : e 0 ∈ T), ev e he (dv (rip' hh hR).P) = div R.P e := ev_dive (G := fun i e => R.P e i) fun _ _ _ => rfl
  have r8 : ∀ e (he : e 0 ∈ T), ev e he (dv (rip' hh hR).Q) = div R.Q e := ev_dive (G := fun i e => R.Q e i) fun _ _ _ => rfl
  have r9 : ∀ e (he : e 0 ∈ T), ev e he ((rip' hh hR).n + (3 * ∑ j, (sky hh).c j) • ((sky hh).I ^ 3 * ((sky hh).H * sz hF))) = R.nu e - ze e * deriv nu (e 0) := fun e he => by
    rw [thin hh hh.ex.nu he]
    simp only [map_add, map_smul, map_mul, map_pow, smul_eq_mul, v_I, v_H]
    change R.nu e + 3 * (∑ j, m j * f j) * (_ * (_ * ze e)) = _
    ring
  have r10 : ∀ e (he : e 0 ∈ T), ev e he ((rip' hh hR).m + (3 * ∑ j, (sky hh).c' j) • ((sky hh).I ^ 3 * ((sky hh).H * sz hF))) = R.mu e - ze e * deriv mu (e 0) := fun e he => by
    rw [thin hh hh.ex.mu he]
    simp only [map_add, map_smul, map_mul, map_pow, smul_eq_mul, v_I, v_H]
    change R.mu e + 3 * (∑ j, m j) * (_ * (_ * ze e)) = _
    ring
  constructor
  · intro O
    exact ⟨(named_iff hh hR hF hC).1 O.h, fun j i => S.ext' fun e he => by rw [r1, map_zero]; exact O.ride e he j i, fun j => S.ext' fun e he => by rw [r2, map_zero]; exact O.sheet e he j,
      fun i => ⟨S.ext' fun e he => by rw [r3, map_zero]; exact (O.even e he i).1, S.ext' fun e he => by rw [r4, map_zero]; exact (O.even e he i).2⟩,
      ⟨S.ext' fun e he => by rw [r5, map_zero]; exact (O.holds e he).1, S.ext' fun e he => by rw [r6, map_zero]; exact (O.holds e he).2⟩,
      S.ext' fun e he => by rw [r7, r9]; exact (O.flux e he).1, S.ext' fun e he => by rw [r8, r10]; exact (O.flux e he).2⟩
  · intro O
    exact { h := (named_iff hh hR hF hC).2 O.N, no_push := hy
            even := fun e he i => ⟨by rw [← r3 i e he, (O.even i).1, map_zero], by rw [← r4 i e he, (O.even i).2, map_zero]⟩
            holds := fun e he => ⟨by rw [← r5 e he, O.holds.1, map_zero], by rw [← r6 e he, O.holds.2, map_zero]⟩
            flux := fun e he => ⟨by rw [← r7 e he, O.fP, r9], by rw [← r8 e he, O.fQ, r10]⟩
            ride := fun e he j i => by rw [← r1 j i e he, O.ride, map_zero]
            sheet := fun e he j => by rw [← r2 j e he, O.sheet, map_zero] }

/-- the wave equation in the plain algebra -/
lemma waves_iff : Waves T a gam ↔ ∀ i j, Rip.ch (sky hh) (sgam hC i j) = 0 := by
  have c : ∀ i j e (he : e 0 ∈ T), ev e he (Rip.ch (sky hh) (sgam hC i j)) = D 0 (D 0 fun z => gam z i j) e + 3 * hub a (e 0) * D 0 (fun z => gam z i j) e - lap (fun z => gam z i j) e / a (e 0) ^ 2 := fun i j e he => by
    have g0 : ∀ e (he : e 0 ∈ T), ev e he (sgam hC i j) = (fun z => gam z i j) e := fun _ _ => rfl
    unfold Rip.ch; rw [map_sub, map_add, map_smul, map_mul, map_mul, map_pow, ev_slope (ev_slope g0 0), ev_slope g0, ev_lap g0, v_H, v_I]
    simp only [smul_eq_mul]; ring
  constructor
  · intro W i j; exact S.ext' fun e he => by rw [c, map_zero]; linarith [W e he i j]
  · intro W e he i j; have := c i j e he; rw [W, map_zero] at this; linarith

include hh hR hF hC in
lemma names_allowed (h : w.lam = 0 ∨ ∀ e, e 0 ∈ (T : Set ℝ) → ∀ i : Fin 3, D i.succ ze e = 0) (W : Waves T a gam) (O : Only T a nu mu xi ze gam R) : Allows w (spread M m f) T (lay (cosmos k a nu mu) R) := by
  rw [n1 k w M m f T a nu mu R hh hR, eqs_iff hh hR O.no_push]
  have P := (only_iff hh hR hF hC O.no_push).1 O
  exact names_eqs (sky_ok hh) P.N (flatw hC) (h.imp id fun h i => S.ext' fun e he => by rw [v_Z, map_zero]; exact h e he i) ((waves_iff hh hC).1 W) P.ride P.sheet P.even P.holds P.fP P.fQ
end

theorem n2 : N2 := by
  intro k w M m f T a nu mu xi ze gam R hh hR hF hC hW h O
  obtain ⟨T, rfl⟩ : ∃ U : Opens ℝ, (U : Set ℝ) = T := ⟨⟨T, hh.op⟩, rfl⟩
  exact names_allowed hh hR hF hC h hW O
end LCC6
