import LCC6_N3
import LCC6_Time
/-! N4: in a universe with matter two ripples whose matter is alike at one time differ by a gravity wave and names, and by nothing else. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {T : Opens ℝ}
/-- the difference -/
noncomputable def Rip.sub (r r' : Rip k T) : Rip k T := ⟨r.tk - r'.tk, fun i => r.dr i - r'.dr i, r.sw - r'.sw, fun i j => r.sk i j - r'.sk i j, fun j i => r.v j i - r'.v j i, r.n - r'.n, r.m - r'.m,
  fun i => r.P i - r'.P i, fun i => r.Q i - r'.Q i, fun i => r.Z i - r'.Z i, fun i => r.X i - r'.X i⟩

section
variable {u : Sky k T} (r r' : Rip k T)
lemma cb_sub (i : Fin 3) : (r.sub r').cb i = r.cb i - r'.cb i := dv_sub _ _
lemma cbf_sub : (r.sub r').cb = fun i => r.cb i - r'.cb i := funext (cb_sub r r')
lemma hl_sub (i : Fin 3) : (r.sub r').hl u i = r.hl u i - r'.hl u i := by
  unfold Rip.hl Rip.sub; simp only [map_sub]; ring
lemma hlf_sub : (r.sub r').hl u = fun i => r.hl u i - r'.hl u i := funext (hl_sub r r')
lemma fl_sub (j : Fin k) (i : Fin 3) : (r.sub r').fl u j i = r.fl u j i - r'.fl u j i := by
  unfold Rip.fl Rip.sub; simp only [map_sub]; ring
lemma dr_sub : dv (r.sub r').dr = dv r.dr - dv r'.dr := dv_sub _ _
lemma v_sub (j : Fin k) : dv ((r.sub r').v j) = dv (r.v j) - dv (r'.v j) := dv_sub _ _
lemma sp_sub : (r.sub r').sp u = r.sp u - r'.sp u := by
  unfold Rip.sp; rw [dr_sub]; unfold Rip.sub; refine S.ext' fun e he => ?_
  simp only [map_sub, map_smul, map_mul, smul_eq_mul]; ring
lemma ch_sub (F G : S T) : Rip.ch u (F - G) = Rip.ch u F - Rip.ch u G := by
  unfold Rip.ch; refine S.ext' fun e he => ?_; simp only [map_add, map_sub, map_smul, map_mul, smul_eq_mul]; ring
lemma bk_sub : (r.sub r').bk u = r.bk u - r'.bk u := by
  unfold Rip.bk; rw [sp_sub]; unfold Rip.sub; refine S.ext' fun e he => ?_; simp only [map_add, map_sub, map_smul, map_mul, smul_eq_mul]; ring
lemma spc_sub (i j : Fin 3) : (r.sub r').spc u i j = r.spc u i j - r'.spc u i j := by
  unfold Rip.spc
  rw [hl_sub, hl_sub, cb_sub, cb_sub, bk_sub, hlf_sub, cbf_sub, dv_sub, dv_sub, show (r.sub r').sk i j = r.sk i j - r'.sk i j from rfl, ch_sub, show (r.sub r').tk = r.tk - r'.tk from rfl, show (r.sub r').sw = r.sw - r'.sw from rfl]
  refine S.ext' fun e he => ?_
  split_ifs <;> (simp only [map_add, map_sub, map_smul, map_mul, map_zero, smul_eq_mul]; ring)
lemma dl_sub (j : Fin k) : (r.sub r').dl j = r.dl j - r'.dl j := by
  unfold Rip.dl; rw [v_sub]; unfold Rip.sub; refine S.ext' fun e he => ?_; simp only [map_add, map_sub, map_smul, map_neg, smul_eq_mul]; ring

/-- the equations are linear -/
theorem eqs_sub {r r' : Rip k T} (O : r.Eqs u) (O' : r'.Eqs u) : (r.sub r').Eqs u := by
  have sm : ∀ c : Fin k → ℝ, ∀ x y : Fin k → S T, ∑ j, c j • (u.I ^ 3 * (x j - y j)) = (∑ j, c j • (u.I ^ 3 * x j)) - ∑ j, c j • (u.I ^ 3 * y j) := fun c x y => by
    rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun j _ => by rw [mul_sub, smul_sub]
  refine ⟨?_, fun i => ?_, fun i j => by rw [spc_sub, O.space, O'.space, sub_zero], fun j i => ?_, fun i => ⟨?_, ?_⟩, ⟨?_, ?_⟩, ?_, ?_⟩
  · have e : ∀ j, dv ((r.sub r').v j) + (3 : ℝ) • (r.sub r').sw = (dv (r.v j) + (3 : ℝ) • r.sw) - (dv (r'.v j) + (3 : ℝ) • r'.sw) := fun j => by
      rw [v_sub, show (r.sub r').sw = r.sw - r'.sw from rfl, smul_sub]; abel
    simp only [e]
    rw [sm, dr_sub, cbf_sub, dv_sub, show (r.sub r').tk = r.tk - r'.tk from rfl, show (r.sub r').sw = r.sw - r'.sw from rfl]
    refine S.ext' fun e he => ?_
    have z := congrArg (ev e he) O.clock
    have z' := congrArg (ev e he) O'.clock
    simp only [map_add, map_sub, map_smul, map_mul, map_zero, smul_eq_mul] at z z' ⊢
    linear_combination z - z'
  · simp only [fl_sub]
    rw [sm (fun j => 2 * u.g j), sp_sub, dr_sub, cb_sub, show (r.sub r').dr i = r.dr i - r'.dr i from rfl, ← O.shift i, ← O'.shift i]
    refine S.ext' fun e he => ?_
    simp only [map_add, map_sub, map_smul, map_mul, smul_eq_mul]; ring
  · rw [fl_sub, map_sub, O.bits, O'.bits, show (r.sub r').tk = r.tk - r'.tk from rfl, map_sub]; abel
  · change d i.succ (r.n - r'.n) = 0; rw [map_sub, (O.even i).1, (O'.even i).1, sub_zero]
  · change d i.succ (r.m - r'.m) = 0; rw [map_sub, (O.even i).2, (O'.even i).2, sub_zero]
  · change dv (fun i => r.Z i - r'.Z i) = 0; rw [dv_sub, O.holds.1, O'.holds.1, sub_zero]
  · change dv (fun i => r.X i - r'.X i) = 0; rw [dv_sub, O.holds.2, O'.holds.2, sub_zero]
  · simp only [v_sub]
    rw [sm]; change dv (fun i => r.P i - r'.P i) = (r.n - r'.n) + _ • (_ * (r.sw - r'.sw)) + _
    rw [dv_sub, O.flux, O'.flux, mul_sub, smul_sub]; abel
  · simp only [v_sub]
    rw [sm]; change dv (fun i => r.Q i - r'.Q i) = (r.m - r'.m) + _ • (_ * (r.sw - r'.sw)) + _
    rw [dv_sub, O.charge, O'.charge, mul_sub, smul_sub]; abel
end

lemma beat_sub {q : Space} {T : Set ℝ} {F G : Event → ℝ} (h : Beat q T F) (h' : Beat q T G) : Beat q T fun e => F e - G e := by
  obtain ⟨c, s, h⟩ := h; obtain ⟨c', s', h'⟩ := h'
  exact ⟨fun t => c t - c' t, fun t => s t - s' t, fun e he => by change F e - G e = _; rw [h e he, h' e he]; ring⟩
lemma one_less {q : Space} {T : Set ℝ} {R R' : Small k} (h : One q T R) (h' : One q T R') : One q T (less R R') :=
  ⟨fun i j => beat_sub (h.h i j) (h'.h i j), beat_sub h.y h'.y, beat_sub h.nu h'.nu, beat_sub h.kap h'.kap, beat_sub h.mu h'.mu, fun i => beat_sub (h.P i) (h'.P i), fun i => beat_sub (h.Q i) (h'.Q i),
    fun i => beat_sub (h.Z i) (h'.Z i), fun i => beat_sub (h.Xi i) (h'.Xi i), fun j i => beat_sub (h.v j i) (h'.v j i)⟩
lemma kept_less {T : Set ℝ} {R R' : Small k} (h : Kept T R) (h' : Kept T R') : Kept T (less R R') := by
  refine ⟨fun e he i j => ?_, fun i j e he => (h.h i j e he).sub (h'.h i j e he), fun e he => (h.y e he).sub (h'.y e he), fun e he => (h.nu e he).sub (h'.nu e he), fun e he => (h.kap e he).sub (h'.kap e he), fun e he => (h.mu e he).sub (h'.mu e he),
    fun e he => (h.P e he).sub (h'.P e he), fun e he => (h.Q e he).sub (h'.Q e he), fun e he => (h.Z e he).sub (h'.Z e he), fun e he => (h.Xi e he).sub (h'.Xi e he), fun j e he => (h.v j e he).sub (h'.v j e he), fun I hI cI => ?_⟩
  · change R.h e i j - R'.h e i j = R.h e j i - R'.h e j i; rw [h.symm e he, h'.symm e he]
  · obtain ⟨L, hL⟩ := h.bound I hI cI
    obtain ⟨L', hL'⟩ := h'.bound I hI cI
    exact ⟨L + L', fun j e he => (norm_sub_le _ _).trans (add_le_add (hL j e he) (hL' j e he))⟩

variable {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} {R R' : Small k}
lemma swell_less (e : Event) : swell a (less R R') e = swell a R e - swell a R' e := by
  unfold swell less; simp only [Matrix.sub_apply, Finset.sum_sub_distrib, sub_div]
lemma rip_less (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) R) (hR' : Kept (T : Set ℝ) R') : rip' hh (kept_less hR hR') = (rip' hh hR).sub (rip' hh hR') := by
  refine Rip.ext (S.ext' fun e he => ?_) (funext fun i => S.ext' fun e he => ?_) (S.ext' fun e he => ?_) (funext fun i => funext fun j => S.ext' fun e he => ?_) (funext fun j => funext fun i => S.ext' fun e he => ?_) (S.ext' fun e he => ?_) (S.ext' fun e he => ?_)
    (funext fun i => S.ext' fun e he => ?_) (funext fun i => S.ext' fun e he => ?_) (funext fun i => S.ext' fun e he => ?_) (funext fun i => S.ext' fun e he => ?_)
  · change tick (less R R') e = tick R e - tick R' e
    unfold tick less; simp only [Matrix.sub_apply]; ring
  · rfl
  · change swell a (less R R') e = swell a R e - swell a R' e; exact swell_less e
  · change skew a (less R R') i j e = skew a R i j e - skew a R' i j e
    unfold skew; rw [swell_less]; change (R.h e i.succ j.succ - R'.h e i.succ j.succ) / _ - _ = _
    split_ifs <;> ring
  all_goals rfl
end

theorem n4 : N4 := by
  intro k w M m f T a nu mu q R R' t0 hh conn hk hq hR hR' h1 h1' A A' h0 al sh
  obtain ⟨T, rfl⟩ : ∃ U : Opens ℝ, (U : Set ℝ) = T := ⟨⟨T, hh.op⟩, rfl⟩
  have O := (n1 k w M m f T a nu mu R hh hR).1 A
  have O' := (n1 k w M m f T a nu mu R' hh hR').1 A'
  have hy := no_push_zero hR hq h1 O
  have hy' := no_push_zero hR' hq h1' O'
  have E := eqs_sub ((eqs_iff hh hR hy).1 O) ((eqs_iff hh hR' hy').1 O')
  have hl := kept_less hR hR'
  have ho := one_less h1 h1'
  have hyl : ∀ e, e 0 ∈ (T : Set ℝ) → (less R R').y e = 0 ∧ (less R R').kap e = 0 := fun e he => by
    change R.y e - R'.y e = 0 ∧ R.kap e - R'.kap e = 0
    rw [(hy e he).1, (hy e he).2, (hy' e he).1, (hy' e he).2]; simp
  have o := sky_ok hh
  have hI : ∀ e (he : e 0 ∈ T), 0 < ev e he (sky hh).I := fun e he => inv_pos.2 (hh.pos _ he)
  haveI : Nonempty (Fin k) := ⟨⟨0, hk⟩⟩
  have hg : 0 < ∑ j, (sky hh).g j := Finset.sum_pos (fun j _ => by have := hh.mass j; have := w.c.hG; have := Real.pi_pos; change 0 < 4 * Real.pi * w.c.G * M j; positivity) Finset.univ_nonempty
  have hK : 1 + 3 * (sky hh).lam / 2 ≠ 0 := fun h => by
    have e0 : (spotAt t0 0) 0 ∈ T := h0
    have z := congrArg (ev _ e0) o.dH
    rw [h, zero_smul, map_zero, map_neg, map_smul, map_pow, smul_eq_mul] at z
    have := mul_pos hg (pow_pos (hI _ e0) 3)
    linarith
  have rl := rip_less hh hR hR'
  have B : Tone q ((rip' hh hR).sub (rip' hh hR')) := by rw [← rl]; exact (tone' hh hl ho).tone
  have Sh : Shape ((rip' hh hR).sub (rip' hh hR')) := by rw [← rl]; exact shape hh hl
  have i1 : ∀ j e (he : e 0 ∈ T), e 0 = t0 → ev e he (((rip' hh hR).sub (rip' hh hR')).dl j) = 0 := fun j e he t => by
    have z := (al e t j).1
    rw [dl_sub]; unfold Rip.dl
    simp only [map_sub, map_neg, map_add, map_smul, smul_eq_mul, v_v, v_sw]
    linear_combination -z
  have i2 : ∀ j i e (he : e 0 ∈ T), e 0 = t0 → ev e he (((rip' hh hR).sub (rip' hh hR')).fl (sky hh) j i) = 0 := fun j i e he t => by
    rw [fl_sub, map_sub, v_fl, v_fl, (al e t j).2 i, sub_self]
  have i3 : (sky hh).lam = 0 → ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he (d 0 (dv ((rip' hh hR).sub (rip' hh hR')).cb) - (4 / 3 : ℝ) • ((sky hh).I ^ 2 * lp' (dv ((rip' hh hR).sub (rip' hh hR')).dr))) = 0 := fun l e he t => by
    have z := sh l e t
    unfold shear at z
    have c1 : ∀ {Q : Small k} (hQ : Kept (T : Set ℝ) Q), ev e he (d 0 (dv (rip' hh hQ).cb)) = D 0 (dive (comb a Q)) e := fun hQ => ev_slope (ev_dive (v_cb hh hQ)) 0 e he
    have c2 : ∀ {Q : Small k} (hQ : Kept (T : Set ℝ) Q), ev e he (lp' (dv (rip' hh hQ).dr)) = lap (dive (drag Q)) e := fun hQ => ev_lap (ev_dive (v_dr hh hQ)) e he
    rw [cbf_sub, dv_sub, dr_sub]
    simp only [map_sub, map_smul, map_mul, map_pow, smul_eq_mul, c1, c2, v_I]
    linear_combination z
  obtain ⟨hs, hp, hf, hd⟩ := fate conn h0 hK hI hg.le o E Sh B hq i1 i2 i3
  rw [← rl] at E hs hp hf hd
  exact nothing_of hh hl hq ho hyl E hs hp hf hd
end LCC6
