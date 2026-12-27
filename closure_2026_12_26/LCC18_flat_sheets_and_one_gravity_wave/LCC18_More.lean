import LCC18_Proof
import LCC18_Coer2
import LCC15_Relabel1
/-! Beside the frozen statements, written after H1 to H6 were proved: three remarks of the frozen text, now proved.
(a) `lcc15_again`: LCC15's H1 and H2 follow from this lane's: they are the case without the wave.
(b) `parting_even`: with p = 0 and q = 0 the universe that parts is LCC13's `cosmos` at all times after its start.
(c) `tied`: on every slice the momentum of all matter and that of the wave are tied by one condition on the whole box.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15

/-- (a) LCC15's two theorems out of this lane's -/
theorem lcc15_again (h1 : H1) (h2 : H2) (h6 : H6) : LCC15.H1 ∧ LCC15.H2 := by
  constructor
  · intro k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc W
    obtain ⟨G, G', -, -⟩ := h6 k w K J A t S S' oJ ht M M' F F'
    exact h1 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' G G' L pc W
  · intro k w K J A B t S oJ ht hA hK hC thr M F W
    obtain ⟨eta, pos, h⟩ := h2 k w K J A B t S oJ ht hA hK hC thr M (h6 k w K J A t S S oJ ht M M F F).1 W
    refine ⟨eta, pos, fun I S' oI tI sI M' F' m b pc c => ?_⟩
    obtain ⟨-, G', v, bx⟩ := h6 k w K I A t S S' oI tI (LCC15.Relabel.motion_mono sI M) M' (LCC15.Beside.flat_mono sI F) F'
    exact h I S' oI tI sI M' G' m (bx.2 b) v pc c

variable {k : ℕ} {w : Law}
/-- with no beat the volume per place is the cube of LCC3's size -/
lemma room_even (hl : w.lam = 0) (hL : 0 < w.Lam) {D : ℝ} (hD : 0 ≤ D) {t : ℝ} (ht : 0 < t) : 0 ≤ size w D t ∧ room w D 0 t = size w D t ^ 3 := by
  have G := w.c.hG; have pi := Real.pi_pos
  have r : 3 / 2 * √(w.Lam / (3 * (1 + 3 * w.lam / 2))) * t = √(3 * w.Lam) * t / 2 := by
    rw [hl, show w.Lam / (3 * (1 + 3 * 0 / 2)) = 3 * w.Lam / 3 ^ 2 by ring, Real.sqrt_div (by positivity), Real.sqrt_sq (by norm_num)]; ring
  have s0 : 0 ≤ Real.sinh (√(3 * w.Lam) * t / 2) := Real.sinh_nonneg_iff.2 (by positivity)
  have c0 : 0 ≤ 8 * Real.pi * w.c.G * D / w.Lam := by positivity
  have two : Real.cosh (√(3 * w.Lam) * t) - 1 = 2 * Real.sinh (√(3 * w.Lam) * t / 2) ^ 2 := by
    have a := Real.cosh_two_mul (√(3 * w.Lam) * t / 2); have b := Real.cosh_sq (√(3 * w.Lam) * t / 2)
    rw [show 2 * (√(3 * w.Lam) * t / 2) = √(3 * w.Lam) * t by ring] at a; linarith
  unfold size room; rw [r]
  refine ⟨by positivity, ?_⟩
  rw [mul_pow, ← Real.rpow_natCast ((_ : ℝ) ^ (1 / 3 : ℝ)), ← Real.rpow_mul c0, ← Real.rpow_natCast (Real.sinh _ ^ (2 / 3 : ℝ)), ← Real.rpow_mul s0, two]
  norm_num; ring
/-- (b) with p = 0 and q = 0 the universe that parts is LCC13's, in every field -/
theorem parting_even (M m f : Fin k → ℝ) (t0 : ℝ) (hl : w.lam = 0) (hL : 0 < w.Lam) (hM : 0 ≤ ∑ j, M j) {e : Event} (he : 0 < e 0) :
    let U := parting w M m f 0 0 t0; let C := cosmos w M m f
    U.N e = C.N e ∧ U.h e = C.h e ∧ U.l e = C.l e ∧ U.F.g e = C.F.g e ∧ U.F.y e = C.F.y e ∧ U.F.nu e = C.F.nu e ∧ U.F.kap e = C.F.kap e ∧ U.F.mu e = C.F.mu e ∧
      U.F.P e = C.F.P e ∧ U.F.Q e = C.F.Q e ∧ U.F.Z e = C.F.Z e ∧ U.F.Xi e = C.F.Xi e ∧ ∀ j, U.F.v j e = C.F.v j e := by
  obtain ⟨s0, r⟩ := room_even hl hL hM he
  have two : room w (∑ j, M j) 0 (e 0) ^ (2 / 3 : ℝ) = size w (∑ j, M j) (e 0) ^ 2 := by
    rw [r, ← Real.rpow_natCast (size w _ _) 3, ← Real.rpow_mul s0]; norm_num
  have h : cut w (∑ j, M j) 0 0 t0 (e 0) = fun i j => if i = j then size w (∑ j, M j) (e 0) ^ 2 else 0 := by
    funext i j; unfold cut lean; rw [two]
    fin_cases i <;> simp
  refine ⟨rfl, h, rfl, ?_, rfl, ?_, rfl, ?_, rfl, rfl, rfl, rfl, fun j => rfl⟩
  · show LCC10.mix 1 0 (cut w (∑ j, M j) 0 0 t0 (e 0)) = even 1 (size w (∑ j, M j) (e 0))
    rw [h]; set a := size w (∑ j, M j) (e 0)
    ext i j
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) j) (fun i => Fin.cases ?_ (fun j => ?_) j) i
    · unfold LCC10.mix even; simp
    · unfold LCC10.mix even; rw [Matrix.diagonal_apply_ne _ (Fin.succ_ne_zero j).symm]; simp
    · unfold LCC10.mix even; rw [Matrix.diagonal_apply_ne _ (Fin.succ_ne_zero i)]; simp
    · unfold LCC10.mix even
      by_cases q : i = j
      · subst q; rw [Matrix.diagonal_apply_eq]; simp only [Matrix.of_apply, Fin.cons_succ, if_true]; fin_cases i <;> simp
      · rw [Matrix.diagonal_apply_ne _ fun h => q (Fin.succ_injective _ h)]; simp [q]
  · show (∑ j, m j * f j) / room w (∑ j, M j) 0 (e 0) = _; rw [r]; rfl
  · show (∑ j, m j) / room w (∑ j, M j) 0 (e 0) = _; rw [r]; rfl

/-- (c) MATTER AND WAVE ARE TIED on every slice: 4 pi G times the momentum of all matter along the height is the wave's beat times the slope of psi, summed over the height. Both are counted times the mean length along the sheets: `Lw` is the momentum per rest mass over r = a/b, so the momentum as measured on the spot times b, and `LZ` the beat times b^3. The momenta without that weight need not cancel -/
theorem tied {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k} (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J) :
    4 * Real.pi * w.c.G * ∑ j, Rd A (fun q => Km K j q * Lw S j t q) = Rd A fun x => LZ S t x * deriv (Lz S t) x := by
  have a := flat_drift oJ hA hK M F ht (φ := fun _ => 1) (φ' := fun _ => 0) ⟨fun x => hasDerivAt_const x 1, continuous_const, fun _ => rfl⟩
  simp only [mul_zero, mul_one] at a
  have z : Rd A (fun _ => (0 : ℝ)) = 0 := by unfold Rd; simp
  rw [z] at a; linarith
#print axioms lcc15_again
#print axioms parting_even
#print axioms tied
end LCC18
