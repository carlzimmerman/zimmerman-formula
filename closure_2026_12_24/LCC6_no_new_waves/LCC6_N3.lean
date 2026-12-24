import LCC6_Fate
import LCC6_N2
/-! N3: in an empty universe nothing rings but gravity waves. And N5 (a): swirls do not wave. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {T : Opens ℝ} {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {q : Space}

/-- a function of one wave number without slopes along space is 0 -/
lemma flat_zero {F : Event → ℝ} (hF : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ F e) (b : Beat q T F) (hq : q ≠ 0) (h0 : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ F e = 0) : ∀ e, e 0 ∈ T → F e = 0 := fun e he => by
  have := Bt.zero_of (bs_mk hF b).bt hq fun i => S.ext' fun e he => by rw [d_mk, ev_mk, map_zero]; exact h0 e he i
  exact congrArg (ev e he) this

lemma sbeat {F : Event → ℝ} (hF : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ F e) (b : Beat q T F) : Bs q (mk F hF) := bs_mk hF b
lemma Bs.time {F : S T} (h : Bs q F) {φ : ℝ → ℝ} (hφ : ∀ s ∈ T, ContDiffAt ℝ ∞ φ s) : Bs q (tm φ hφ * F) := by
  obtain ⟨c, s, h⟩ := h
  exact ⟨fun t => φ t * c t, fun t => φ t * s t, fun e he => by rw [map_mul, ev_tm, h]; ring⟩

variable (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) R)

/-- the fields of a ripple of one wave number -/
structure Tone' (q : Space) (r : Rip k T) : Prop where
  tk : Bs q r.tk
  dr : ∀ i, Bs q (r.dr i)
  sw : Bs q r.sw
  sk : ∀ i j, Bs q (r.sk i j)
  v : ∀ j i, Bs q (r.v j i)
lemma Tone'.tone {r : Rip k T} (h : Tone' q r) : Tone q r := ⟨h.tk.bt, fun i => (h.dr i).bt, h.sw.bt, fun i j => (h.sk i j).bt, fun j i => (h.v j i).bt⟩

lemma tone' (h1 : One q T R) : Tone' q (rip' hh hR) := by
  have hs : ∀ i j, Bs q (mk (fun e => R.h e i j) (hR.h i j) : S T) := fun i j => sbeat _ (h1.h i j)
  have hI : ∀ s ∈ T, ContDiffAt ℝ ∞ (fun t => (a t)⁻¹) s := inv_cd hh
  have hw : Bs q (rip' hh hR).sw := by
    have e : (rip' hh hR).sw = (1 / 6 : ℝ) • (tm _ hI * (tm _ hI * (mk (fun e => R.h e (0 : Fin 3).succ (0 : Fin 3).succ) (hR.h _ _) + mk (fun e => R.h e (1 : Fin 3).succ (1 : Fin 3).succ) (hR.h _ _) + mk (fun e => R.h e (2 : Fin 3).succ (2 : Fin 3).succ) (hR.h _ _)))) := S.ext' fun e he => by
      have p := hh.pos _ he
      simp only [map_smul, map_mul, map_add, ev_mk, ev_tm, smul_eq_mul]
      change swell a R e = _
      unfold swell; rw [Fin.sum_univ_three]; field_simp
    rw [e]; exact ((((((hs _ _).add (hs _ _)).add (hs _ _)).time hI).time hI).smul _)
  refine ⟨?_, fun i => hs 0 i.succ, hw, fun i j => ?_, fun j i => sbeat _ (h1.v j i)⟩
  · have e : (rip' hh hR).tk = (-(1 / 2) : ℝ) • mk (fun e => R.h e 0 0) (hR.h 0 0) := S.ext' fun e he => by
      rw [map_smul, ev_mk, smul_eq_mul, v_tk]; unfold tick; ring
    rw [e]; exact (hs 0 0).smul _
  · have e : (rip' hh hR).sk i j = tm _ hI * (tm _ hI * mk (fun e => R.h e i.succ j.succ) (hR.h _ _)) - (if i = j then (2 : ℝ) • (rip' hh hR).sw else 0) := S.ext' fun e he => by
      have p := hh.pos _ he
      rw [map_sub, map_mul, map_mul, ev_mk, ev_tm, apply_ite (ev e he), map_smul, map_zero, v_sw, v_sk, smul_eq_mul]
      unfold skew; field_simp
    rw [e]
    refine (((hs _ _).time hI).time hI).sub ?_
    split_ifs
    · exact hw.smul _
    · exact Bs.zero

lemma shape : Shape (rip' hh hR) := by
  have b := bent_ok hh.smooth hh.pos hR
  refine ⟨fun i j => S.ext' fun e he => b.symm e he i j, S.ext' fun e he => ?_⟩
  rw [map_sum, map_zero]; exact b.trace e he

include hR in
lemma no_push_zero (hq : q ≠ 0) (h1 : One q T R) (O : Follows w M m f T a nu mu R) : ∀ e, e 0 ∈ (T : Set ℝ) → R.y e = 0 ∧ R.kap e = 0 := fun e he =>
  ⟨flat_zero hR.y h1.y hq (fun e he i => (O.no_push e he i).1) e he, flat_zero hR.kap h1.kap hq (fun e he i => (O.no_push e he i).2) e he⟩

lemma K_ok (hh : Home w M m f T a nu mu) : (sky hh).lam = w.lam := rfl

/-- the names and the wave read back as functions -/
lemma read_back (hy : ∀ e, e 0 ∈ (T : Set ℝ) → R.y e = 0 ∧ R.kap e = 0) {X : Fin 3 → S T} {Z : S T} {g : Fin 3 → Fin 3 → S T} (hZ : w.lam ≠ 0 → Z = 0) (hg : ∀ i j, Bs q (g i j)) (F : Flatw g) (W : ∀ i j, Rip.ch (sky hh) (g i j) = 0)
    (O : OnlyS (sky hh) X Z g (rip' hh hR)) : Nothing w q T a nu mu R := by
  let xi : Event → Space := fun e => WithLp.toLp 2 fun i => fill (X i).1 e
  let ze : Event → ℝ := fill Z.1
  let gam : Event → Fin 3 → Fin 3 → ℝ := fun e i j => fill (g i j).1 e
  have hF : Fair (T : Set ℝ) xi ze := fun e he => ⟨(contDiffAt_piLp 2).2 fun i => (X i).2 e he, Z.2 e he⟩
  have hC : Cross (T : Set ℝ) gam := by
    refine ⟨fun i j e he => (g i j).2 e he, fun e he i j => ?_, fun e he => ?_, fun e he j => ?_⟩
    · change fill (g i j).1 e = fill (g j i).1 e; rw [F.symm]
    · have := congrArg (ev e he) F.trace
      rw [map_sum, map_zero] at this; simp only [ev_fill] at this; exact this
    · have := congrArg (ev e he) (F.even j)
      rw [map_zero] at this; unfold dv at this; rw [map_sum] at this; exact this
  have e1 : sx hF = X := funext fun i => S.ext' fun e he => by rw [ev_fill (X i)]; rfl
  have e2 : sz hF = Z := S.ext' fun e he => by rw [ev_fill Z]; rfl
  have e3 : sgam hC = g := funext fun i => funext fun j => S.ext' fun e he => by rw [ev_fill (g i j)]; rfl
  refine ⟨xi, ze, gam, hF, hC, (waves_iff hh hC).2 (by rw [e3]; exact W), fun i j => (hg i j).beat fun e he => ev_fill _ he, fun l e he => ?_, (only_iff hh hR hF hC hy).2 (by rw [e1, e2, e3]; exact O)⟩
  change fill Z.1 e = 0
  rw [← ev_fill Z he, hZ l, map_zero]

/-- where nothing is left -/
lemma nothing_of (hq : q ≠ 0) (h1 : One q T R) (hy : ∀ e, e 0 ∈ (T : Set ℝ) → R.y e = 0 ∧ R.kap e = 0) (E : (rip' hh hR).Eqs (sky hh)) (hs : (sky hh).lam • (rip' hh hR).sg (sky hh) q = 0)
    (hp : (rip' hh hR).psi q + (sky hh).H * (rip' hh hR).sg (sky hh) q = 0) (hf : ∀ j i, (rip' hh hR).fl (sky hh) j i = d i.succ ((rip' hh hR).sg (sky hh) q)) (hd : ∀ j, (rip' hh hR).dl j = (3 : ℝ) • ((sky hh).H * (rip' hh hR).sg (sky hh) q)) :
    Nothing w q T a nu mu R := by
  have B' := tone' hh hR h1
  have B := B'.tone
  have Sh := shape hh hR
  obtain ⟨N, Ev, W, ride, sheet⟩ := finish (sky_ok hh) E Sh B hq hs hp hf hd
  have F := gm_flat Sh B hq
  have sv : ∀ j, dv ((rip' hh hR).v j) = -dv ((rip' hh hR).xi q) := fun j => eq_neg_of_add_eq_zero_left (sheet j)
  have fx : ∀ c : Fin k → ℝ, (3 * ∑ j, c j) • ((sky hh).I ^ 3 * (rip' hh hR).sw) + ∑ j, c j • ((sky hh).I ^ 3 * dv ((rip' hh hR).v j)) = (3 * ∑ j, c j) • ((sky hh).I ^ 3 * ((sky hh).H * (-(rip' hh hR).sg (sky hh) q))) := fun c => by
    simp only [sv, N.sw, ← Finset.sum_smul]
    refine S.ext' fun e he => ?_
    simp only [map_add, map_smul, map_mul, map_neg, smul_eq_mul]; ring
  have cbs : ∀ i, Bs q ((rip' hh hR).cb i) := fun i => Bs.dv fun l => B'.sk l i
  have dds : Bs q (dv (rip' hh hR).cb) := Bs.dv cbs
  have xis : ∀ i, Bs q ((rip' hh hR).xi q i) := fun i => by
    have e : (rip' hh hR).xi q i = (-(1 / qq q)) • (rip' hh hR).cb i - (1 / (4 * qq q ^ 2)) • d i.succ (dv (rip' hh hR).cb) := by unfold Rip.xi; rw [neg_smul]
    rw [e]; exact ((cbs i).smul _).sub ((dds.d i).smul _)
  have gs : ∀ i j, Bs q ((rip' hh hR).gm q i j) := fun i j => by
    unfold Rip.gm
    refine (((B'.sk i j).sub ?_).sub ((xis j).d i)).sub ((xis i).d j)
    split_ifs
    · exact dds.smul _
    · exact Bs.zero
  refine read_back hh hR hy (fun l => ?_) gs F W ⟨N, ride, sheet, E.even, E.holds, by rw [E.flux, add_assoc, fx], by rw [E.charge, add_assoc, fx]⟩
  rw [(smul_eq_zero.1 hs).resolve_left l, neg_zero]

include hh hR in
lemma nothing_allowed (hN : Nothing w q T a nu mu R) : Allows w (spread M m f) T (lay (cosmos k a nu mu) R) := by
  obtain ⟨xi, ze, gam, hF, hC, W, -, l, O⟩ := hN
  refine names_allowed hh hR hF hC ?_ W O
  by_cases l0 : w.lam = 0
  · exact Or.inl l0
  · right; intro e he i
    have : D i.succ ze e = D i.succ (fun _ => (0 : ℝ)) e := D_near ((nearT he).mono fun z hz => l l0 z hz) _
    rw [this]; simp [D]
end

theorem n3 : N3 := by
  intro w M m f T a nu mu q R hh hK hq hR h1
  obtain ⟨T, rfl⟩ : ∃ U : Opens ℝ, (U : Set ℝ) = T := ⟨⟨T, hh.op⟩, rfl⟩
  refine ⟨fun A => ?_, nothing_allowed hh hR⟩
  have O := (n1 0 w M m f T a nu mu R hh hR).1 A
  have hy := no_push_zero hR hq h1 O
  have E := (eqs_iff hh hR hy).1 O
  have B := (tone' hh hR h1).tone
  have p := (qq_pos hq).ne'
  have SU0 : (rip' hh hR).SU (sky hh) q = 0 := by unfold Rip.SU; simp
  have SD0 : (rip' hh hR).SD (sky hh) q = 0 := by unfold Rip.SD; rw [SU0]; simp
  refine nothing_of hh hR hq h1 hy E ?_ ?_ (fun j => j.elim0) fun j => j.elim0
  · have := lamG (sky_ok hh) E (shape hh hR) B hq
    rw [SU0, mul_zero, smul_zero, add_zero, smul_comm] at this
    exact (smul_eq_zero.1 this).resolve_left p
  · have := G1 (sky_ok hh) E B hq
    rw [SD0, mul_zero] at this
    exact (smul_eq_zero.1 this).resolve_left p

/-- N5 (a) -/
theorem n5a : ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k), Home w M m f T a nu mu → Kept T R → Allows w (spread M m f) T (lay (cosmos k a nu mu) R) →
    ∀ e, e 0 ∈ T → ∀ (j : Fin k) (i l : Fin 3), D 0 (fun z => D i.succ (flow a R j l) z - D l.succ (flow a R j i) z) e = 0 := by
  intro k w M m f T a nu mu R hh hR A e he j i l
  obtain ⟨T, rfl⟩ : ∃ U : Opens ℝ, (U : Set ℝ) = T := ⟨⟨T, hh.op⟩, rfl⟩
  have O := (n1 k w M m f T a nu mu R hh hR).1 A
  have b : ∀ i, d 0 ((rip' hh hR).fl (sky hh) j i) = -d i.succ (rip' hh hR).tk := fun i => S.ext' fun e he => by
    rw [map_neg, ev_slope (v_fl hh hR j i), ev_slope (v_tk hh hR)]; exact O.bits e he j i
  have z : d 0 (d i.succ ((rip' hh hR).fl (sky hh) j l) - d l.succ ((rip' hh hR).fl (sky hh) j i)) = 0 := by
    rw [map_sub, d_comm 0 i.succ, d_comm 0 l.succ, b, b, map_neg, map_neg, d_comm i.succ l.succ, sub_self]
  have g : ∀ e (he : e 0 ∈ T), ev e he (d i.succ ((rip' hh hR).fl (sky hh) j l) - d l.succ ((rip' hh hR).fl (sky hh) j i)) = D i.succ (flow a R j l) e - D l.succ (flow a R j i) e := fun e he => by
    rw [map_sub, ev_slope (v_fl hh hR j l), ev_slope (v_fl hh hR j i)]
  rw [← ev_slope g 0 e he, z, map_zero]
end LCC6
