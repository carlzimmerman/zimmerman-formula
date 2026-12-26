import LCC11_False
import LCC11_S3
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on. -/
open Set
namespace LCC11
open LCC1 LCC2 LCC3
open LCC9 (spread grad lap)

/-- all six targets as frozen in LCC11_Statement.lean -/
theorem targets : S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6 := ⟨s1, s2, s3, s4, s5, s6⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨f1, f2, f3, f4, f5⟩

/-- S3, S4 and S5 in one breath (told after the freeze; nothing new in it): near every event of every smooth state, whatever small and short ripple the action itself allows in a box, however large, has none of its own in the clock's rate, the helper's spreading, the push's slope and, where there is a push, the flux;
    and how fast it bends the slices passes as light does -/
theorem in_one_breath (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Scene k) (z : Event) (R : ℝ) (b : Space) (v : Fin k → Space) (o f L : ℝ) (J : Set ℝ) (G : Rip k)
    (A : Near w K S z R b v) (o0 : 0 ≤ o) (f0 : 0 ≤ f) (of0 : o * f = 0) (hL : 0 < L) (oJ : IsOpen J) (hc : J.OrdConnected) (Sm : Smooth J G) (F : Fits L J G) (al : Allowed w K S z o f J G) (e : Event) (he : e 0 ∈ J) :
    (G.a e = 0 ∧ spread G.l e = 0 ∧ grad G.u e = 0 ∧ (b ≠ 0 → G.p e = 0)) ∧ ∀ i j, D 0 (D 0 fun z => rate G z i j) e = o ^ 2 * lap (fun z => rate G z i j) e := by
  have O := (s3 k w K S z R b v o f J G A o0 f0 of0 oJ Sm).1 al
  have hv := fun j => (A.speed j).2
  exact ⟨(s4 k _ o f L b _ _ v J G A.low o0 f0 of0 hL hv oJ hc Sm F O e he).1, (s5 k _ o f L b _ _ v J G A.low o0 f0 of0 hL hv oJ hc Sm F O).1 e he⟩
end LCC11

#print axioms LCC11.s1
#print axioms LCC11.s2
#print axioms LCC11.s3
#print axioms LCC11.s4
#print axioms LCC11.s5
#print axioms LCC11.s6
#print axioms LCC11.f1
#print axioms LCC11.f2
#print axioms LCC11.f3
#print axioms LCC11.f4
#print axioms LCC11.f5
#print axioms LCC11.targets
#print axioms LCC11.altered_false
#print axioms LCC11.in_one_breath
