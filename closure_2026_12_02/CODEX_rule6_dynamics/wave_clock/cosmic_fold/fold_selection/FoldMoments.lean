import Mathlib.Tactic

namespace FoldMoments

/-- Integrate a function of inverse Lorentz factor with three radial streams.
    Moving energy weights in each speed bin split equally between its two signs. -/
def three (a : ℝ) (f : ℝ → ℝ) : ℝ := 2*f 1 + 3*f (1-2*a)

def five (a : ℝ) (f : ℝ → ℝ) : ℝ := f 1 + 3*f (1-a) + f (1-3*a)

theorem quadraticMoments (a c₀ c₁ c₂ : ℝ) :
    three a (fun y => c₀+c₁*y+c₂*y^2) = five a (fun y => c₀+c₁*y+c₂*y^2) := by
  unfold three five
  ring

/-- Energy, radial stress, and rest-number density (common particle mass is one). -/
theorem sources (a : ℝ) :
    three a (fun _ => 1) = five a (fun _ => 1) ∧
    three a (fun y => 1-y^2) = five a (fun y => 1-y^2) ∧
    three a id = five a id := by
  unfold three five
  simp only [id_eq]
  refine ⟨?_, ?_, ?_⟩ <;> ring

/-- Pairwise cancellation gives the signed flux and signed number-current identities. -/
theorem oddPair (w v y : ℝ) : w/2*v+w/2*(-v)=0 ∧ w/2*v*y+w/2*(-v)*y=0 := by
  constructor <;> ring

/-- For positive distinct inverse factors below one, squared physical speeds decrease strictly. -/
theorem decreasingSpeedSq {x y : ℝ} (hx : 0 < x) (h : x < y) (hy : y < 1) :
    0 < 1-y^2 ∧ 1-y^2 < 1-x^2 ∧ 1-x^2 < 1 := by
  have ha : 0 < (1-y)*(1+y) := mul_pos (by linarith) (by linarith)
  have hb : 0 < (y-x)*(y+x) := mul_pos (by linarith) (by linarith)
  have hc := mul_pos hx hx
  refine ⟨?_, ?_, ?_⟩ <;> nlinarith

/-- Each of the three nonzero speed magnitudes is physical and different from the others. -/
theorem speedSupport {a : ℝ} (ha : 0 < a) (hb : a < 1/3) :
    0 < 1-(1-a)^2 ∧ 1-(1-a)^2 < 1-(1-2*a)^2 ∧
    1-(1-2*a)^2 < 1-(1-3*a)^2 ∧ 1-(1-3*a)^2 < 1 := by
  have h₁ := decreasingSpeedSq (x := 1-2*a) (y := 1-a) (by linarith) (by linarith) (by linarith)
  have h₂ := decreasingSpeedSq (x := 1-3*a) (y := 1-2*a) (by linarith) (by linarith) (by linarith)
  exact ⟨h₁.1, h₁.2.1, h₂.2.1, h₂.2.2⟩

/-- Distinct positive magnitudes supply exactly three and five signed velocities. -/
theorem distinctSignedSupport {v₁ v₂ v₃ : ℝ} (h₁ : 0 < v₁) (h₂ : 0 < v₂) (h₃ : v₁ < v₃) :
    ({0,v₂,-v₂} : Finset ℝ).card = 3 ∧ ({0,v₁,-v₁,v₃,-v₃} : Finset ℝ).card = 5 := by
  classical
  have h₄ : 0 < v₃ := lt_trans h₁ h₃
  have areDistinct : 0 ≠ v₂ ∧ 0 ≠ -v₂ ∧ v₂ ≠ -v₂ ∧
      0 ≠ v₁ ∧ 0 ≠ -v₁ ∧ 0 ≠ v₃ ∧ 0 ≠ -v₃ ∧ v₁ ≠ -v₁ ∧ v₁ ≠ v₃ ∧
      v₁ ≠ -v₃ ∧ -v₁ ≠ v₃ ∧ -v₁ ≠ -v₃ ∧ v₃ ≠ -v₃ := by
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith
  rcases areDistinct with ⟨a,b,c,d,e,f,g,h,i,j,k,l,m⟩
  simp [Finset.card_insert_of_notMem, a,b,c,d,e,f,g,h,i,j,k,l,m]

noncomputable def speed (y : ℝ) : ℝ := Real.sqrt (1-y^2)

theorem physicalSupports {a : ℝ} (ha : 0 < a) (hb : a < 1/3) :
    ({0,speed (1-2*a),-speed (1-2*a)} : Finset ℝ).card = 3 ∧
    ({0,speed (1-a),-speed (1-a),speed (1-3*a),-speed (1-3*a)} : Finset ℝ).card = 5 := by
  obtain ⟨h₁,h₂,h₃,_⟩ := speedSupport ha hb
  apply distinctSignedSupport
  · exact Real.sqrt_pos.2 h₁
  · exact Real.sqrt_pos.2 (lt_trans h₁ h₂)
  · exact Real.sqrt_lt_sqrt h₁.le (lt_trans h₂ h₃)

/-- The cubic inverse-Lorentz moment is a direct distinguishing observable. -/
theorem cubicDifference (a : ℝ) : five a (fun y => y^3) - three a (fun y => y^3) = -6*a^3 := by
  unfold three five
  ring

theorem distinguishingMoment {a : ℝ} (ha : 0 < a) : five a (fun y => y^3) < three a (fun y => y^3) := by
  have h := cubicDifference a
  have hp : 0 < a^3 := by positivity
  linarith

/-- Any deterministic reading of the three nonzero stress/current components,
    even after adding identical sources for a folding pair, gives identical
    answers. The two populations above require different rank labels. -/
theorem noMomentRank (a pairEnergy pairStress pairNumber : ℝ) (rank : ℝ → ℝ → ℝ → ℕ) :
    ¬ (rank (pairEnergy + three a (fun _ => 1)) (pairStress + three a (fun y => 1-y^2))
             (pairNumber + three a id) = 2 ∧
       rank (pairEnergy + five a (fun _ => 1)) (pairStress + five a (fun y => 1-y^2))
             (pairNumber + five a id) = 3) := by
  obtain ⟨hE,hP,hN⟩ := sources a
  rw [hE,hP,hN]
  rintro ⟨second,third⟩
  omega

#print axioms noMomentRank
#print axioms quadraticMoments
#print axioms sources
#print axioms oddPair
#print axioms decreasingSpeedSq
#print axioms speedSupport
#print axioms distinctSignedSupport
#print axioms physicalSupports
#print axioms cubicDifference
#print axioms distinguishingMoment

end FoldMoments
