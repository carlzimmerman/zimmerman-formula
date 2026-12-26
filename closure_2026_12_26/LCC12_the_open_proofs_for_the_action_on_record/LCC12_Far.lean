import LCC12_Main
import LCC5_Homes
/-! LCC12, added after the freeze (found and proved by the second reader). (1) In a small ripple beside matter a helper whose spreading is the same all over each slice spreads by nothing, however fast it grows outwards, as long as zeta and xi are bounded on every slice. So F5's example is not about the helper alone: it needs xi to grow outwards too.
(2) What E10, E12 and E14 (b) ask for holds together with cold charge 1 and state 1: such a wave of density is there.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff RealInnerProductSpace
namespace LCC12Added
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6 LCC12

section
variable {k : ℕ} {T : Opens ℝ} {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {l : Event → Space}

/-- the identity itself, at every place (LCC12_Quiet has only its slopes) -/
lemma full_law (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) R) (hl : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ l e) (l0 : w.lam = 0) (O : LCC12.Follows w M m f T a nu mu R l) :
    ∃ N : S T, (∀ e (he : e 0 ∈ T), ev e he N = 8 * Real.pi * w.c.G * (nu (e 0) * R.y e + mu (e 0) * R.kap e)) ∧
      (3 * ∑ j, (sky hh).g j) • ((sky hh).I * sig hh hl) - lp' (sig hh hl) = (3 / 2 : ℝ) • ((sky hh).A ^ 2 * ((sky hh).H * N)) := by
  have o := sky_ok hh
  have cn : ∀ t ∈ T, ContDiffAt ℝ ∞ nu t ∧ ContDiffAt ℝ ∞ mu t := fun t ht => by
    have h := hh.set1 (core_smooth hh.smooth hh.pos hR)
    exact ⟨h.cn t ht, h.cm t ht⟩
  let N : S T := (8 * Real.pi * w.c.G) • (tm nu (fun t ht => (cn t ht).1) * mk R.y hR.y + tm mu (fun t ht => (cn t ht).2) * mk R.kap hR.kap)
  have v_s : ∀ e (he : e 0 ∈ T), ev e he (sig hh hl) = puff a l e := fun _ _ => rfl
  have v_F : ∀ e (he : e 0 ∈ T), ev e he ((2 : ℝ) • (d 0 (rip' hh hR).sw - (sky hh).H * (rip' hh hR).tk - sig hh hl)) = feed a R l e := fun e he => by
    simp only [map_smul, map_sub, map_mul, smul_eq_mul]; rw [ev_slope (v_sw hh hR), v_H, v_tk, v_s]; rfl
  refine ⟨N, fun e he => rfl, between o l0 (shape hh hR) (r := rip' hh hR) (s := sig hh hl) (N := N) rfl ?_ ?_ ?_⟩
  · refine S.ext' fun e he => ?_
    have z := O.clock e he
    simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_sum, map_zero, smul_eq_mul]
    rw [ev_slope (v_sw hh hR), v_H, v_I, v_tk, v_sw, v_s, ev_dive (v_dr hh hR), ev_lap (v_sw hh hR), ev_dive (v_cb hh hR)]
    simp only [v_v]
    have s : ∑ j, (sky hh).g j * ((a (e 0))⁻¹ ^ 3 * (LCC4.div (R.v j) e + 3 * swell a R e)) = 4 * Real.pi * w.c.G * (∑ j, M j * (LCC4.div (R.v j) e + 3 * swell a R e)) / a (e 0) ^ 3 := by
      rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by simp only [sky]; ring
    rw [s]; unfold gain at z; linear_combination z
  · intro i; refine S.ext' fun e he => ?_
    have z := O.shift e he i
    simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_sum, smul_eq_mul]
    have q := ev_slope v_F i.succ e he
    simp only [map_sub, map_smul, smul_eq_mul] at q
    rw [q, v_I, ev_lap (v_dr hh hR i), ev_slope (ev_dive (v_dr hh hR)), ev_slope (v_cb hh hR i)]
    simp only [v_fl]
    have s : ∑ j, 2 * (sky hh).g j * ((a (e 0))⁻¹ ^ 3 * LCC6.flow a R j i e) = 8 * Real.pi * w.c.G * (∑ j, M j * LCC6.flow a R j i e) / a (e 0) ^ 3 := by
      rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by simp only [sky]; ring
    rw [s]; linear_combination z
  · intro i; refine S.ext' fun e he => ?_
    have z := O.space e he i i
    simp only [ite_true] at z
    have q := ev_slope v_F 0 e he
    have q0 := v_F e he
    generalize (2 : ℝ) • (d 0 (rip' hh hR).sw - (sky hh).H * (rip' hh hR).tk - sig hh hl) = FF at q q0 ⊢
    simp only [map_add (ev e he), map_sub (ev e he), map_smul (ev e he), map_mul (ev e he), map_pow, smul_eq_mul, map_zero]
    rw [ev_slope (v_hl hh hR i), v_ch, ev_slope (v_cb hh hR i), ev_dive (v_hl hh hR), ev_dive (v_cb hh hR), v_A, v_H, v_I, v_tk, q, q0,
      ev_slope (ev_slope (v_ts hh hR) i.succ) i.succ e he, ev_lap (v_ts hh hR) e he]
    have n : ev e he N = 8 * Real.pi * w.c.G * (nu (e 0) * R.y e + mu (e 0) * R.kap e) := rfl
    have g : ∑ j, (sky hh).g j = 4 * Real.pi * w.c.G * ∑ j, M j := (Finset.mul_sum _ _ _).symm
    rw [n, g]
    unfold ask at z
    linear_combination z

/-- told at one place: 12 pi G rho a^2 s - lap s = 12 pi G a^2 H (nu y + mu kap) -/
theorem at_a_place (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) R) (hl : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ l e) (l0 : w.lam = 0) (O : LCC12.Follows w M m f T a nu mu R l) (e : Event) (he : e 0 ∈ (T : Set ℝ)) :
    12 * Real.pi * w.c.G * (∑ j, M j) / a (e 0) * puff a l e - lap (puff a l) e = 12 * Real.pi * w.c.G * a (e 0) ^ 2 * hub a (e 0) * (nu (e 0) * R.y e + mu (e 0) * R.kap e) := by
  obtain ⟨N, hN, B⟩ := full_law hh hR hl l0 O
  have h := congrArg (ev e he) B
  simp only [map_sub, map_smul, map_mul, map_pow, smul_eq_mul] at h
  rw [v_I, v_A, v_H, hN, ev_lap (G := puff a l) (fun _ _ => rfl)] at h
  have g : ∑ j, (sky hh).g j = 4 * Real.pi * w.c.G * ∑ j, M j := (Finset.mul_sum _ _ _).symm
  rw [g] at h
  change _ * (_ * puff a l e) - _ = _ at h
  rw [div_eq_mul_inv]; linear_combination h

/-- a helper of any growth that spreads evenly spreads by nothing, unless nu y + mu kap is not zero -/
theorem even_needs_kap (hh : Home w M m f T a nu mu) (hk : 0 < k) (hR : Kept (T : Set ℝ) R) (hl : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ l e) (l0 : w.lam = 0) (O : LCC12.Follows w M m f T a nu mu R l)
    (ev0 : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ∀ i : Fin 3, D i.succ (fun z => LCC4.div l z) e = 0) (e : Event) (he : e 0 ∈ (T : Set ℝ)) (n0 : nu (e 0) * R.y e + mu (e 0) * R.kap e = 0) : LCC4.div l e = 0 := by
  have h := at_a_place hh hR hl l0 O e he
  have p := hh.pos _ he
  let L' : Fin 3 → S T := fun i => mk (fun e => l e i) fun e he => at_coord (hl e he) i
  have hI : ∀ s ∈ T, ContDiffAt ℝ ∞ (fun t => (a t)⁻¹) s := inv_cd hh
  have es : sig hh hl = tm _ hI * (tm _ hI * (tm _ hI * LCC6.dv L')) := S.ext' fun e he => by
    rw [map_mul, map_mul, map_mul, ev_tm, ev_dive (G := fun i e => l e i) (fun _ _ _ => rfl) e he]
    change puff a l e = _
    have p := hh.pos _ he
    unfold puff; rw [show LCC4.div l e = dive (fun i e => l e i) e from rfl]; field_simp
  have v_s : ∀ e (he : e 0 ∈ T), ev e he (sig hh hl) = puff a l e := fun _ _ => rfl
  have v_d : ∀ e (he : e 0 ∈ T), ev e he (LCC6.dv L') = LCC4.div l e := fun e he => ev_dive (G := fun i e => l e i) (fun _ _ _ => rfl) e he
  have D1 : ∀ z : Event, z 0 ∈ (T : Set ℝ) → ∀ i : Fin 3, D i.succ (puff a l) z = 0 := fun z hz i => by
    have s0 : D i.succ (LCC4.div l) z = 0 := ev0 z hz i
    rw [← ev_slope v_s i.succ z hz, es, d_time _ (d_tm i _), d_time _ (d_tm i _), d_time _ (d_tm i _), map_mul, map_mul, map_mul, ev_slope v_d i.succ z hz, s0]
    simp
  have L : lap (puff a l) e = 0 := by
    unfold lap
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [D_near (F := fun _ => 0) (F' := D i.succ (puff a l)) ((nearT he).mono fun z hz => D1 z hz i) i.succ]
    exact D_const _ _ _
  rw [L, n0, mul_zero, sub_zero] at h
  have g0 : 0 < ∑ j, M j := Finset.sum_pos (fun j _ => hh.mass j) ⟨⟨0, hk⟩, Finset.mem_univ _⟩
  have G0 := w.c.hG
  have : 0 < 12 * Real.pi * w.c.G * (∑ j, M j) / a (e 0) := by have := Real.pi_pos; positivity
  have q : puff a l e = 0 := (mul_eq_zero.1 h).resolve_left this.ne'
  unfold puff at q
  exact (div_eq_zero_iff.1 q).resolve_right (pow_ne_zero 3 p.ne')
end

/-- the same said of what the action allows: Z and Xi bounded on every slice, the helper as large as it likes -/
theorem even_spreading_is_none (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (l : Event → Space) (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) (hk : 0 < k) (hR : Kept T R)
    (hl : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ l e) (A : LCC12.Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun r e => r • l e))
    (hB : ∀ t ∈ T, ∃ B : ℝ, ∀ e : Event, e 0 = t → ‖R.Z e‖ ≤ B ∧ ‖R.Xi e‖ ≤ B) (ev0 : ∀ e : Event, e 0 ∈ T → ∀ i : Fin 3, D i.succ (fun z => LCC4.div l z) e = 0) : ∀ e : Event, e 0 ∈ T → LCC4.div l e = 0 := by
  intro e he
  have O := (e9 k w M m f T a nu mu R l l0 hh hR hl).1 A
  obtain ⟨B, hB⟩ := hB _ he
  have sT : ∀ z : Event, z 0 = e 0 → z 0 ∈ T := fun z hz => hz ▸ he
  have cy : ∀ z : Event, z 0 = e 0 → R.y z = R.y e := fun z hz => slice_const (t := e 0) (fun z hz => (hR.y z (sT z hz)).of_le (by simp)) (fun z hz i => (O.no_push z (sT z hz) i).1) hz rfl
  have ck : ∀ z : Event, z 0 = e 0 → R.kap z = R.kap e := fun z hz => slice_const (t := e 0) (fun z hz => (hR.kap z (sT z hz)).of_le (by simp)) (fun z hz i => (O.no_push z (sT z hz) i).2) hz rfl
  have y0 := slice_even (L := R.Z) (t := e 0) (fun z hz => (hR.Z z (sT z hz)).of_le (by simp)) (fun z hz => (hB z hz).1) (c := R.y e) fun z hz => by rw [← (O.holds z (sT z hz)).1, cy z hz]
  have k0 := slice_even (L := R.Xi) (t := e 0) (fun z hz => (hR.Xi z (sT z hz)).of_le (by simp)) (fun z hz => (hB z hz).2) (c := R.kap e) fun z hz => by rw [← (O.holds z (sT z hz)).2, ck z hz]
  obtain ⟨T, rfl⟩ : ∃ U : Opens ℝ, (U : Set ℝ) = T := ⟨⟨T, hh.op⟩, rfl⟩
  exact even_needs_kap hh hk hR hl l0 O ev0 e he (by rw [y0, k0]; ring)

/-- a wave of density with cold charge in a universe with matter: E12 (b)'s and so E10's and E14 (b)'s hypotheses hold together -/
theorem a_wave_is_there : ∃ (w : Law) (a nu mu : ℝ → ℝ) (q : Space) (r : ℝ) (G : Ripple 1) (al be ga : ℝ → ℝ) (h : Fin 1 → ℝ → ℝ), w.lam = 0 ∧ 0 < r ∧ q ≠ 0 ∧ Home w I1 I1 (fun _ => 1) (Ioo (1 - r) (1 + r)) a nu mu ∧
    Wave (Ioo (1 - r) (1 + r)) q al be ga h G ∧ LCC12.Allows w (spread I1 I1 fun _ => 1) (Ioo (1 - r) (1 + r)) (stir (cosmos 1 a nu mu) a G) (fun _ _ => 0) ∧ h 0 1 = 1 ∧ nu 1 ≠ 0 := by
  let w : Law := { ones with lam := 0, Lam := 0 }
  have hk : 0 < 1 + 3 * w.lam / 2 := by change 0 < 1 + 3 * (0 : ℝ) / 2; norm_num
  have hA : 0 < ∑ j, I1 j := ones_all.2.2
  have hh := matter_home (w := w) (M := I1) (m := I1) (f := fun _ => 1) continuous_const hk rfl (fun _ => one_pos) hA
  have q0 : (EuclideanSpace.single 0 1 : Space) ≠ 0 := by intro z; have := congrArg (fun v : Space => v 0) z; simp at this
  obtain ⟨r, r0, sub, G, al, be, ga, h, sm, wv, A, s⟩ := e12.2 1 w I1 I1 (fun _ => 1) (Ioi 0) _ _ _ (EuclideanSpace.single 0 1) (fun _ => 1) (fun _ => 0) 1 rfl hh one_pos q0 (mem_Ioi.2 one_pos)
  refine ⟨w, _, _, _, _, r, G, al, be, ga, h, rfl, r0, q0, ⟨isOpen_Ioo, fun t ht => hh.smooth t (sub ht), fun t ht => hh.pos t (sub ht), hh.thr, hh.mass, ?_⟩, wv, A, (s 0).1, ?_⟩
  · exact ⟨fun t ht => hh.ex.y t (sub ht), fun t ht => hh.ex.kap t (sub ht), fun t ht => hh.ex.nu t (sub ht), fun t ht => hh.ex.mu t (sub ht), fun t ht => hh.ex.first t (sub ht), fun t ht => hh.ex.second t (sub ht)⟩
  · have p := hh.pos 1 (mem_Ioi.2 one_pos)
    have : 0 < (∑ j, I1 j * 1) / grown w (∑ j, I1 j) 1 ^ 3 := by simp only [mul_one]; positivity
    exact this.ne'

#print axioms at_a_place
#print axioms even_spreading_is_none
#print axioms a_wave_is_there
end LCC12Added
