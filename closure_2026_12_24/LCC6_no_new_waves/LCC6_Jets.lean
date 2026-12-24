import LCC6_Soft
import LCC6_Split
import LCC4_Fields
/-! The second change of the whole action, once by any ripple R, once by any change of the fields. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ}
/-- what the shift alone gives in gravity's part -/
noncomputable def gravS (w : Law) (a : ℝ → ℝ) (R : Small k) (t : Test k) (e : Event) : ℝ :=
  gravRS w.lam w.Lam (a (e 0)) (deriv a (e 0)) 0 0 (fun j => R.h e 0 j) (fun _ => 0) (fun _ => 0) (fun c j => D c (fun z => R.h z 0 j) e) (t.H e) (slopes t.H e) / (16 * Real.pi * w.c.G)
/-- and in the paths of the bits -/
noncomputable def bitS (M : Fin k → ℝ) (R : Small k) (t : Test k) (e : Event) : ℝ := ∑ j, M j * ∑ i : Fin 3, R.h e 0 i.succ * D 0 (fun x => t.V j x i) e
/-- the second change of the whole action per volume and time -/
noncomputable def mixN (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (t : Test k) (e : Event) : ℝ :=
  mixW w M m st a nu mu (core a R) (bent a R) t e + gravS w a R t e + bitS M R t e
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {t : Test k}

lemma model_jetN (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hR : Kept T R) (ht : Good T t) (hO : IsOpen T) {e : Event} (he : e 0 ∈ T) :
    ∃ x y z, Jet (fun r s => modelB w M m st a nu mu (core a R) R.h t (r, s, e)) x y z (mixN w M m st a nu mu R t e) := by
  have p := pa _ he
  have hG := core_smooth hT pa hR
  have hH : ∀ i j, t.H e i j = t.H e j i := fun i j => (ht.symm e).apply j i
  have hK : ∀ c i j, slopes t.H e c i j = slopes t.H e c j i := fun c i j => by unfold slopes D; congr 3; funext z; exact (ht.symm z).apply j i
  have b0 := whole pa hR he
  have fl := (bent_ok hT pa hR).flat hO he
  obtain ⟨xa, ya, za, Ja⟩ := grav_jet p (deriv a (e 0)) (tick R e) (swell a R e) (fun j => R.h e 0 j) (fun c => D c (tick R) e) (fun c => D c (swell a R) e) (fun c j => D c (fun z => R.h z 0 j) e) hH hK w.lam w.Lam
  obtain ⟨xb, yb, zb, Jb⟩ := gravW_jet p (deriv a (e 0)) fl hH hK w.lam w.Lam
  obtain ⟨x1, y1, z1, J1⟩ := gra_both w.lam w.Lam p (deriv a (e 0)) (Ja.same (g := fun r s => gra w.lam w.Lam (met (a (e 0)) (rp (a (e 0)) (tick R e) (swell a R e) fun j => R.h e 0 j) (t.H e) r s)
    (slo (a (e 0)) (deriv a (e 0)) (rk (a (e 0)) (deriv a (e 0)) (swell a R e) (fun c => D c (tick R) e) (fun c => D c (swell a R) e) fun c j => D c (fun z => R.h z 0 j) e) (slopes t.H e) r s)) fun r s => rfl) Jb
  have J2 := (vol_jet p (R.h e) (t.H e)).mul (((((((drift_jet R.P t.P R.y t.y e).add ((two_jet R.y t.y e).mul ((Jet.fixed (nu (e 0))).add (two_jet R.nu t.nu e)))).add
    ((two_jet R.kap t.kap e).mul ((Jet.fixed (mu (e 0))).add (two_jet R.mu t.mu e)))).add (drift_jet R.Q t.Q R.kap t.kap e)).add (drift_jet R.Z t.Z R.nu t.nu e)).add (drift_jet R.Xi t.Xi R.mu t.mu e)))
  have J3 : ∀ j, ∃ x y z, Jet (fun r s => bitzB (M j) (m j) (st j) a (core a R) R.h t j (r, s, e)) x y z (bitRS (M j) (m j) (st j) a (core a R) t j e - M j * ∑ i : Fin 3, R.h e 0 i.succ * D 0 (fun x => t.V j x i) e) := fun j => by
    have hX : ∀ i l, Jet (fun r s => gatB a R.h t (r, s, e) (there (R.v j) (t.V j) (r, s, e)) i l) (even 1 (a (e 0)) i l) (R.h e i l) (t.H e i l)
        ((∑ c : Fin 3, t.V j e c * D c.succ (fun z => R.h z i l) e) + ∑ c : Fin 3, R.v j e c * D c.succ (fun z => t.H z i l) e) := fun i l =>
      (((Jet.fixed (even 1 (a (e 0)) i l)).add (two_there (v := R.v j) (V := t.V j) (hR.h i l e he) ((ht.H i l).1.contDiffAt))).vals (by simp) (by simp) (by simp) (by simp)).same fun r s => by
        simp [gatB, met, two, add_assoc]
    obtain ⟨n, N⟩ := lapse_there p (β := R.h e) (h := t.H e) (κ := Matrix.of fun i l => (∑ c : Fin 3, t.V j e c * D c.succ (fun z => R.h z i l) e) + ∑ c : Fin 3, R.v j e c * D c.succ (fun z => t.H z i l) e) hX
    have Rt := root_there p (β := R.h e) (h := t.H e) (κ := Matrix.of fun i l => (∑ c : Fin 3, t.V j e c * D c.succ (fun z => R.h z i l) e) + ∑ c : Fin 3, R.v j e c * D c.succ (fun z => t.H z i l) e) hX
      (fun i => D 0 (fun x => R.v j x i) e) (fun i => D 0 (fun x => t.V j x i) e)
    have Y := ((two_there (v := R.v j) (V := t.V j) (hR.y e he) ht.y.1.contDiffAt).scale (st j)).add (two_there (v := R.v j) (V := t.V j) (hR.kap e he) ht.kap.1.contDiffAt)
    refine ⟨_, _, _, (((Rt.scale (M j)).add ((Y.scale (m j)).mul N)).vals rfl rfl rfl ?_).same fun r s => ?_⟩
    · have b00 : ∀ c : Fin 3, D c.succ (fun z => R.h z 0 0) e = -(2 * D c.succ (tick R) e) := fun c => by
        have : (fun z => R.h z 0 0) = fun z => (-2) * tick R z := by funext z; unfold tick; ring
        rw [this, ((HasD.of (c := c.succ) (tick_cd hR he)).cmul (-2)).v]; ring
      have b01 : ∀ i : Fin 3, R.h e i.succ 0 = R.h e 0 i.succ := fun i => hR.symm e he _ _
      have b02 : R.h e 0 0 = -(2 * tick R e) := by unfold tick; ring
      have h01 : ∀ i : Fin 3, t.H e i.succ 0 = t.H e 0 i.succ := fun i => hH _ _
      simp only [Matrix.of_apply, b00, b01, b02, h01, bitRS, core, D0', Fin.sum_univ_three]
      ring
    · simp only [bitzB, speed, core]
  choose x3 y3 z3 J3 using J3
  have J2' := J2.vals rfl rfl rfl (c' := pushRS nu mu a (core a R) t e) (by
    unfold pushRS core
    rw [b0]
    simp only [Fin.sum_univ_four]
    simp [rp, wp, ev, fl.g0, fl.gt]
    field_simp; ring)
  refine ⟨_, _, _, ((((J1.scale (1 / (16 * Real.pi * w.c.G))).add J2').sub (Jet.sum Finset.univ fun j _ => J3 j)).vals rfl rfl rfl ?_).same fun r s => ?_⟩
  · unfold mixN mixW mix gravS bitS
    rw [grav_split, Finset.sum_sub_distrib]
    have z1 : (fun j : Fin 4 => D j (core a R).B e) = fun _ => 0 := by funext j; exact D0' _ _
    have z2 : (fun c j : Fin 4 => D c (D j (core a R).B) e) = fun _ _ => 0 := by
      funext c j; have : D j (core a R).B = fun _ => 0 := by funext z; exact D0' _ _
      rw [this]; exact D0' _ _
    rw [z1, z2]
    simp only [core]; ring
  · unfold modelB pushes gra
    simp only [gatB, katB, whole_slopes hO hT pa hR he, core]
    rw [← b0]
    ring
end
end LCC6
