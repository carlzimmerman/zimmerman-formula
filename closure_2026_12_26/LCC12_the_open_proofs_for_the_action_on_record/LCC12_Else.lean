import LCC12_Quiet
import LCC6_N4
import LCC6_N5
/-! E14: there is nothing else that matter or light can feel. With the even clock theta's ripple is 0 for a ripple of one wave number; this fixes how the clock is read, as the old clock's lam did. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

section
variable {k : ℕ} {T : Opens ℝ}

/-- theta's ripple in the plain algebra -/
noncomputable def gn (u : Sky k T) (r : Rip k T) : S T := (3 : ℝ) • (d 0 r.sw - u.H * r.tk) - u.I ^ 2 * LCC6.dv r.dr

variable {u : Sky k T} {q : Space} {r : Rip k T}
lemma gn_eq (o : u.Ok) (hq : q ≠ 0) : gn u r = (3 : ℝ) • (d 0 (r.psi q) - u.H * r.tk) + qq q • (u.I ^ 2 * r.sg u q) := by
  have p := (qq_pos hq).ne'
  unfold gn Rip.psi Rip.sg
  refine S.ext' fun e he => ?_
  have q2 := AI2 o e he
  simp only [map_add, map_sub, map_smul, map_mul, map_neg, map_pow, smul_eq_mul]
  linear_combination (norm := (field_simp; ring1)) (3 / (4 * qq q)) * ev e he (d 0 (LCC6.dv r.cb)) * q2

lemma gn_tone (o : u.Ok) (B : Tone q r) : Bt q (gn u r) := (((B.sw.d 0).sub (B.tk.time o.sH)).smul _).sub ((Bt.dv B.dr).time fun i => d_pow (o.sI i) 2)

/-- where theta has no ripple, the clock's potential is fixed by the momentum of the matter -/
lemma gn_sg (o : u.Ok) (O : r.Eqs u) (l0 : u.lam = 0) (B : Tone q r) (hq : q ≠ 0) (z : gn u r = 0) : qq q • r.sg u q + (3 : ℝ) • (u.I * r.SU u q) = 0 := by
  rw [gn_eq o hq] at z
  have w := s2 o O B hq
  rw [l0] at w
  refine S.ext' fun e he => ?_
  have q2 := AI2 o e he
  have z' := congrArg (ev e he) z
  have w' := congrArg (ev e he) w
  simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_zero, smul_eq_mul] at z' w' ⊢
  linear_combination ev e he u.A ^ 2 * z' - 3 / 2 * ev e he u.A ^ 2 * w' - (qq q * ev e he (r.sg u q) + 3 * ev e he u.I * ev e he (r.SU u q)) * q2

/-- a ripple that is only names of places has no ripple of theta -/
lemma gn_named (o : u.Ok) {X : Fin 3 → S T} {g : Fin 3 → Fin 3 → S T} (N : Named u X 0 g r) : gn u r = 0 := by
  have e : r.dr = fun i => u.A ^ 2 * d 0 (X i) := funext fun i => by rw [N.dr, map_zero, sub_zero]
  unfold gn
  rw [e, N.sw, N.tk, dv_time (fun i => d_pow (o.sA i) 2), ← d_dv]
  simp only [map_zero, mul_zero, add_zero, sub_zero, map_smul]
  refine S.ext' fun e he => ?_
  have q2 := AI2 o e he
  simp only [map_sub, map_smul, map_mul, map_pow, map_zero, smul_eq_mul]
  linear_combination -ev e he (d 0 (LCC6.dv X)) * q2

lemma gn_sub (r r' : Rip k T) : gn u (r.sub r') = gn u r - gn u r' := by
  unfold gn; rw [dr_sub]; unfold Rip.sub; refine S.ext' fun e he => ?_
  simp only [map_sub, map_smul, map_mul, smul_eq_mul]; ring
end

section
variable {k : ℕ} {T : Opens ℝ} {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {q : Space}
variable (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) R)

lemma v_gn (e : Event) (he : e 0 ∈ T) : ev e he (gn (sky hh) (rip' hh hR)) = gain a R e := by
  unfold gn gain; simp only [map_sub, map_smul, map_mul, map_pow, smul_eq_mul]
  rw [ev_slope (v_sw hh hR), v_H, v_tk, v_I, ev_dive (v_dr hh hR)]; ring

/-- theta's ripple is the same all over a slice and of one wave number: so it is 0 -/
lemma gn_zero (hq : q ≠ 0) (h1 : One q T R) (L : ∀ e, e 0 ∈ (T : Set ℝ) → ∀ i : Fin 3, D i.succ (gain a R) e = 0) : gn (sky hh) (rip' hh hR) = 0 :=
  Bt.zero_of (gn_tone (sky_ok hh) (tone' hh hR h1).tone) hq fun i => S.ext' fun e he => by rw [ev_slope (v_gn hh hR) i.succ e he, map_zero]; exact L e he i

/-- the names and the wave read back as functions; the clock is read as it is -/
lemma read_back0 (hy : ∀ e, e 0 ∈ (T : Set ℝ) → R.y e = 0 ∧ R.kap e = 0) {X : Fin 3 → S T} {g : Fin 3 → Fin 3 → S T} (hg : ∀ i j, Bs q (g i j)) (F : Flatw g) (W : ∀ i j, Rip.ch (sky hh) (g i j) = 0)
    (O : OnlyS (sky hh) X 0 g (rip' hh hR)) : LCC12.Nothing q T a nu mu R := by
  let xi : Event → Space := fun e => WithLp.toLp 2 fun i => fill (X i).1 e
  let gam : Event → Fin 3 → Fin 3 → ℝ := fun e i j => fill (g i j).1 e
  have hX : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ xi e := fun e he => (contDiffAt_piLp 2).2 fun i => (X i).2 e he
  have hF : Fair (T : Set ℝ) xi (fun _ => 0) := fun e he => ⟨hX e he, contDiffAt_const⟩
  have hC : Cross (T : Set ℝ) gam := by
    refine ⟨fun i j e he => (g i j).2 e he, fun e he i j => ?_, fun e he => ?_, fun e he j => ?_⟩
    · change fill (g i j).1 e = fill (g j i).1 e; rw [F.symm]
    · have := congrArg (ev e he) F.trace
      rw [map_sum, map_zero] at this; simp only [ev_fill] at this; exact this
    · have := congrArg (ev e he) (F.even j)
      rw [map_zero] at this; unfold LCC6.dv at this; rw [map_sum] at this; exact this
  have e1 : sx hF = X := funext fun i => S.ext' fun e he => by rw [ev_fill (X i)]; rfl
  have e2 : sz hF = 0 := S.ext' fun e he => by rw [map_zero]; rfl
  have e3 : sgam hC = g := funext fun i => funext fun j => S.ext' fun e he => by rw [ev_fill (g i j)]; rfl
  exact ⟨xi, gam, hX, hC, (waves_iff hh hC).2 (by rw [e3]; exact W), fun i j => (hg i j).beat fun e he => ev_fill _ he, (only_iff hh hR hF hC hy).2 (by rw [e1, e2, e3]; exact O)⟩

/-- where nothing is left -/
lemma nothing0 (hq : q ≠ 0) (h1 : One q T R) (hy : ∀ e, e 0 ∈ (T : Set ℝ) → R.y e = 0 ∧ R.kap e = 0) (E : (rip' hh hR).Eqs (sky hh)) (hs : (rip' hh hR).sg (sky hh) q = 0)
    (hp : (rip' hh hR).psi q = 0) (hf : ∀ j i, (rip' hh hR).fl (sky hh) j i = 0) (hd : ∀ j, (rip' hh hR).dl j = 0) : LCC12.Nothing q T a nu mu R := by
  have B' := tone' hh hR h1
  have B := B'.tone
  have Sh := shape hh hR
  obtain ⟨N, Ev, W, ride, sheet⟩ := finish (sky_ok hh) E Sh B hq (by rw [hs, smul_zero]) (by rw [hp, hs, mul_zero, add_zero]) (fun j i => by rw [hf, hs, map_zero]) fun j => by rw [hd, hs, mul_zero, smul_zero]
  rw [hs, neg_zero] at N
  have F := gm_flat Sh B hq
  have sv : ∀ j, LCC6.dv ((rip' hh hR).v j) = -LCC6.dv ((rip' hh hR).xi q) := fun j => eq_neg_of_add_eq_zero_left (sheet j)
  have fx : ∀ c : Fin k → ℝ, (3 * ∑ j, c j) • ((sky hh).I ^ 3 * (rip' hh hR).sw) + ∑ j, c j • ((sky hh).I ^ 3 * LCC6.dv ((rip' hh hR).v j)) = (3 * ∑ j, c j) • ((sky hh).I ^ 3 * ((sky hh).H * 0)) := fun c => by
    simp only [sv, N.sw, ← Finset.sum_smul]
    refine S.ext' fun e he => ?_
    simp only [map_add, map_smul, map_mul, map_neg, map_zero, smul_eq_mul]; ring
  have cbs : ∀ i, Bs q ((rip' hh hR).cb i) := fun i => Bs.dv fun l => B'.sk l i
  have dds : Bs q (LCC6.dv (rip' hh hR).cb) := Bs.dv cbs
  have xis : ∀ i, Bs q ((rip' hh hR).xi q i) := fun i => by
    have e : (rip' hh hR).xi q i = (-(1 / qq q)) • (rip' hh hR).cb i - (1 / (4 * qq q ^ 2)) • d i.succ (LCC6.dv (rip' hh hR).cb) := by unfold Rip.xi; rw [neg_smul]
    rw [e]; exact ((cbs i).smul _).sub ((dds.d i).smul _)
  have gs : ∀ i j, Bs q ((rip' hh hR).gm q i j) := fun i j => by
    unfold Rip.gm
    refine (((B'.sk i j).sub ?_).sub ((xis j).d i)).sub ((xis i).d j)
    split_ifs
    · exact dds.smul _
    · exact Bs.zero
  exact read_back0 hh hR hy gs F W ⟨N, ride, sheet, E.even, E.holds, by rw [E.flux, add_assoc, fx], by rw [E.charge, add_assoc, fx]⟩

include hh hR in
/-- the way back: it is allowed, and theta has no ripple -/
lemma nothing_back (hN : LCC12.Nothing q T a nu mu R) : LCC5.Allows w (spread M m f) T (lay (cosmos k a nu mu) R) ∧ ∀ e, e 0 ∈ (T : Set ℝ) → ∀ i : Fin 3, D i.succ (gain a R) e = 0 := by
  obtain ⟨xi, gam, hX, hC, W, b, O⟩ := hN
  have hF : Fair (T : Set ℝ) xi (fun _ => 0) := fun e he => ⟨hX e he, contDiffAt_const⟩
  refine ⟨nothing_allowed hh hR (q := q) ⟨xi, fun _ => 0, gam, hF, hC, W, b, fun _ _ _ => rfl, O⟩, fun e he i => ?_⟩
  have N := ((only_iff hh hR hF hC O.no_push).1 O).N
  have e2 : sz hF = 0 := S.ext' fun e he => by rw [map_zero]; rfl
  rw [e2] at N
  have z := gn_named (sky_ok hh) N
  rw [← ev_slope (v_gn hh hR) i.succ e he, z, map_zero, map_zero]
end

/-- in still space a gravity wave of one wave number rings at light's own frequency -/
lemma rings {q : Space} (hq : q ≠ 0) {gam : Event → Fin 3 → Fin 3 → ℝ} (hC : Cross univ gam) (W : Waves univ (fun _ => 1) gam) (b : ∀ i j, Beat q univ fun e => gam e i j) (e : Event) (i j : Fin 3) :
    let e0 : Event := Fin.cons 0 fun l => e l.succ
    gam e i j = gam e0 i j * Real.cos (‖q‖ * e 0) + D 0 (fun z => gam z i j) e0 * (Real.sin (‖q‖ * e 0) / ‖q‖) := by
  have hp : 0 < ‖q‖ := norm_pos_iff.2 hq
  have n2 : qq q = ‖q‖ ^ 2 := by rw [EuclideanSpace.norm_sq_eq]; unfold qq; exact Finset.sum_congr rfl fun i _ => by rw [Real.norm_eq_abs, sq_abs]
  let T : Opens ℝ := ⊤
  have sm : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => gam z i j) e := fun e _ => hC.smooth i j e (mem_univ _)
  let F : S T := mk (fun z => gam z i j) sm
  have bF : Bt q F := (bs_mk sm (b i j)).bt
  have mem : ∀ t : ℝ, t ∈ T := fun t => trivial
  have dd : ∀ t, HasDerivAt (fun s => fill F.1 (spotAt s e)) (fill (d 0 F).1 (spotAt t e)) t := fun t => line F e (mem t)
  have dd2 : ∀ t, HasDerivAt (fun s => fill (d 0 F).1 (spotAt s e)) (-(‖q‖ ^ 2 * fill F.1 (spotAt t e))) t := fun t => by
    refine (line (d 0 F) e (mem t)).congr_deriv ?_
    have ht : spotAt t e 0 ∈ T := mem t
    rw [← ev_fill _ ht, ← ev_fill _ ht]
    have w0 := W (spotAt t e) (mem_univ _) i j
    have a1 : ev (spotAt t e) ht (d 0 (d 0 F)) = D 0 (D 0 fun z => gam z i j) (spotAt t e) := ev_slope (G := D 0 fun z => gam z i j) (ev_slope (G := fun z => gam z i j) (fun _ _ => rfl) 0) 0 _ ht
    have a2 : ev (spotAt t e) ht (lp' F) = lap (fun z => gam z i j) (spotAt t e) := ev_lap (G := fun z => gam z i j) (fun _ _ => rfl) _ ht
    rw [bF.lp, map_neg, map_smul, smul_eq_mul, n2] at a2
    have hb : hub (fun _ : ℝ => (1 : ℝ)) (spotAt t e 0) = 0 := by simp [hub]
    rw [hb] at w0
    rw [a1, a2]; simpa using w0
  have z := spring hp dd dd2 (e 0)
  have v : ∀ t (G : Event → ℝ) (hG : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ G e), fill (mk G hG).1 (spotAt t e) = G (spotAt t e) := fun t G hG => by rw [← ev_fill (mk G hG) (e := spotAt t e) (mem t)]; rfl
  have v2 : fill (d 0 F).1 (spotAt 0 e) = D 0 (fun z => gam z i j) (spotAt 0 e) := by
    rw [← ev_fill (d 0 F) (e := spotAt 0 e) (mem 0)]; exact ev_slope (G := fun z => gam z i j) (fun _ _ => rfl) 0 _ (mem 0)
  simp only [v2] at z
  rw [v _ _ sm, v _ _ sm, spotAt_self] at z
  exact z

/-- E14 (a) -/
theorem e14a (w : Law) (M m f : Fin 0 → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R : Small 0) (l : Event → Space) (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) (hq : q ≠ 0) (hR : Kept T R) (h1 : One q T R)
    (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) (bl : ∀ i : Fin 3, Beat q T fun e => l e i) :
    LCC12.Allows w (spread M m f) T (lay (cosmos 0 a nu mu) R) (fun r e => r • l e) ↔ LCC12.Nothing q T a nu mu R ∧ ∀ e, e 0 ∈ T → LCC4.div l e = 0 := by
  rw [e10 0 w M m f T a nu mu R l l0 hh hR hl (Or.inr ⟨q, hq, bl⟩)]
  obtain ⟨T, rfl⟩ : ∃ U : Opens ℝ, (U : Set ℝ) = T := ⟨⟨T, hh.op⟩, rfl⟩
  constructor
  · rintro ⟨A, L, z⟩
    refine ⟨?_, z⟩
    have O := (n1 0 w M m f T a nu mu R hh hR).1 A
    have hy := no_push_zero hR hq h1 O
    have E := (eqs_iff hh hR hy).1 O
    have B := (tone' hh hR h1).tone
    have p := (qq_pos hq).ne'
    have SU0 : (rip' hh hR).SU (sky hh) q = 0 := by unfold Rip.SU; simp
    have SD0 : (rip' hh hR).SD (sky hh) q = 0 := by unfold Rip.SD; rw [SU0]; simp
    have s0 : (rip' hh hR).sg (sky hh) q = 0 := by
      have := gn_sg (sky_ok hh) E l0 B hq (gn_zero hh hR hq h1 L)
      rw [SU0, mul_zero, smul_zero, add_zero] at this
      exact (smul_eq_zero.1 this).resolve_left p
    refine nothing0 hh hR hq h1 hy E s0 ?_ (fun j => j.elim0) fun j => j.elim0
    have := G1 (sky_ok hh) E B hq
    rw [SD0, mul_zero, s0, mul_zero, add_zero] at this
    exact (smul_eq_zero.1 this).resolve_left p
  · rintro ⟨N, z⟩
    obtain ⟨A, L⟩ := nothing_back hh hR N
    exact ⟨A, L, z⟩

/-- E14 (b) -/
theorem e14b (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R R' : Small k) (l l' : Event → Space) (t0 : ℝ) (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) (conn : IsPreconnected T) (hk : 0 < k) (hq : q ≠ 0)
    (hR : Kept T R) (hR' : Kept T R') (h1 : One q T R) (h1' : One q T R') (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) (hl' : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l' e) (bl : ∀ i : Fin 3, Beat q T fun e => l e i) (bl' : ∀ i : Fin 3, Beat q T fun e => l' e i)
    (A : LCC12.Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun r e => r • l e)) (A' : LCC12.Allows w (spread M m f) T (lay (cosmos k a nu mu) R') (fun r e => r • l' e)) (h0 : t0 ∈ T) (al : Alike a t0 R R') :
    LCC12.Nothing q T a nu mu (less R R') ∧ ∀ e, e 0 ∈ T → LCC4.div l e = 0 ∧ LCC4.div l' e = 0 := by
  obtain ⟨A, L, z⟩ := (e10 k w M m f T a nu mu R l l0 hh hR hl (Or.inr ⟨q, hq, bl⟩)).1 A
  obtain ⟨A', L', z'⟩ := (e10 k w M m f T a nu mu R' l' l0 hh hR' hl' (Or.inr ⟨q, hq, bl'⟩)).1 A'
  refine ⟨?_, fun e he => ⟨z e he, z' e he⟩⟩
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
  have p := qq_pos hq
  have hI : ∀ e (he : e 0 ∈ T), 0 < ev e he (sky hh).I := fun e he => inv_pos.2 (hh.pos _ he)
  haveI : Nonempty (Fin k) := ⟨⟨0, hk⟩⟩
  have hg : 0 < ∑ j, (sky hh).g j := Finset.sum_pos (fun j _ => by have := hh.mass j; have := w.c.hG; have := Real.pi_pos; change 0 < 4 * Real.pi * w.c.G * M j; positivity) Finset.univ_nonempty
  have hK : 1 + 3 * (sky hh).lam / 2 ≠ 0 := by rw [show (sky hh).lam = 0 from l0]; norm_num
  have rl := rip_less hh hR hR'
  have B : Tone q ((rip' hh hR).sub (rip' hh hR')) := by rw [← rl]; exact (tone' hh hl ho).tone
  have Sh : Shape ((rip' hh hR).sub (rip' hh hR')) := by rw [← rl]; exact shape hh hl
  have g0 : gn (sky hh) ((rip' hh hR).sub (rip' hh hR')) = 0 := by rw [gn_sub, gn_zero hh hR hq h1 L, gn_zero hh hR' hq h1' L', sub_zero]
  have gs := gn_sg o E l0 B hq g0
  have i1 : ∀ j e (he : e 0 ∈ T), e 0 = t0 → ev e he (((rip' hh hR).sub (rip' hh hR')).dl j) = 0 := fun j e he t => by
    have z := (al e t j).1
    rw [dl_sub]; unfold Rip.dl
    simp only [map_sub, map_neg, map_add, map_smul, smul_eq_mul, v_v, v_sw]
    linear_combination -z
  have i2 : ∀ j i e (he : e 0 ∈ T), e 0 = t0 → ev e he (((rip' hh hR).sub (rip' hh hR')).fl (sky hh) j i) = 0 := fun j i e he t => by
    rw [fl_sub, map_sub, v_fl, v_fl, (al e t j).2 i, sub_self]
  -- at t0 no momentum is left, so the clock's potential is 0 there
  have i3 : (sky hh).lam = 0 → ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he (d 0 (LCC6.dv ((rip' hh hR).sub (rip' hh hR')).cb) - (4 / 3 : ℝ) • ((sky hh).I ^ 2 * lp' (LCC6.dv ((rip' hh hR).sub (rip' hh hR')).dr))) = 0 := fun _ e he t => by
    have U0 : ev e he (((rip' hh hR).sub (rip' hh hR')).SU (sky hh) q) = 0 := by
      unfold Rip.SU; rw [map_sum]
      refine Finset.sum_eq_zero fun j _ => ?_
      unfold Rip.U; rw [map_smul, map_neg, map_smul, slice_dv (i2 j) e he t, smul_zero, neg_zero, smul_zero]
    have z := congrArg (ev e he) gs
    simp only [map_add, map_smul, map_mul, map_zero, smul_eq_mul, U0, mul_zero, add_zero] at z
    have z1 := (mul_eq_zero.1 z).resolve_left p.ne'
    have q2 := AI2 o e he
    have p' := p.ne'
    rw [(Bt.dv B.dr).lp]
    unfold Rip.sg at z1
    simp only [map_sub, map_smul, map_mul, map_neg, map_pow, smul_eq_mul] at z1 ⊢
    linear_combination (norm := (field_simp; ring1)) -(4 * qq q ^ 2 / 3) * ev e he (sky hh).I ^ 2 * z1 - ev e he (d 0 (LCC6.dv ((rip' hh hR).sub (rip' hh hR')).cb)) * q2
  obtain ⟨-, hp, hf, hd⟩ := fate conn h0 hK hI hg.le o E Sh B hq i1 i2 i3
  -- all streams carry the same momentum, and theta has no ripple: so none
  have hU : ((rip' hh hR).sub (rip' hh hR')).SU (sky hh) q = (∑ j, (sky hh).g j) • ((rip' hh hR).sub (rip' hh hR')).sg (sky hh) q := by
    unfold Rip.SU; rw [Finset.sum_smul]
    refine Finset.sum_congr rfl fun j _ => ?_
    congr 1
    unfold Rip.U
    have : ((rip' hh hR).sub (rip' hh hR')).fl (sky hh) j = fun i : Fin 3 => d i.succ (((rip' hh hR).sub (rip' hh hR')).sg (sky hh) q) := funext (hf j)
    rw [this, dv_grad, (B.sg o).lp]
    have p' := p.ne'
    refine S.ext' fun e he => ?_; simp only [map_smul, map_neg, smul_eq_mul]; field_simp
  have s0 : ((rip' hh hR).sub (rip' hh hR')).sg (sky hh) q = 0 := S.ext' fun e he => by
    have z := congrArg (ev e he) gs
    rw [hU] at z
    simp only [map_add, map_smul, map_mul, map_zero, smul_eq_mul] at z
    have c : 0 < qq q + 3 * (ev e he (sky hh).I * ∑ j, (sky hh).g j) := by have := hI e he; positivity
    rw [map_zero]
    exact (mul_eq_zero.1 (show (qq q + 3 * (ev e he (sky hh).I * ∑ j, (sky hh).g j)) * ev e he (((rip' hh hR).sub (rip' hh hR')).sg (sky hh) q) = 0 by linear_combination z)).resolve_left c.ne'
  rw [← rl] at E hp hf hd s0
  refine nothing0 hh hl hq ho hyl E s0 ?_ (fun j i => ?_) fun j => ?_
  · rwa [s0, mul_zero, add_zero] at hp
  · rw [hf, s0, map_zero]
  · rw [hd, s0, mul_zero, smul_zero]

theorem e14 : E14 := by
  refine ⟨e14a, e14b, fun w M m f q R l l0 hh hq hR h1 hl bl A => ?_⟩
  obtain ⟨⟨xi, gam, hX, hC, W, b, O⟩, z⟩ := (e14a w M m f univ _ _ _ q R l l0 hh hq hR h1 (fun e _ => hl e) bl).1 A
  exact ⟨fun e => z e (mem_univ _), xi, gam, fun e => hX e (mem_univ _), hC, O, fun e i j => rings hq hC W b e i j⟩
end LCC12
