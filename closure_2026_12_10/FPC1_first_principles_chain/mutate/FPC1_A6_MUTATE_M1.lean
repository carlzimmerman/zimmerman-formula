import FPC1_A6

/-!
FPC1 addendum A6, MUTATE twin A6-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the scratch directory, see
`fpc1_a6_mutate.out`); every definition is the main file's.
Planted error: the attractive Euler equation (v_t + v v_x = psi_x - Phi_x, i.e. free fall falls into wells of the +N
source) claimed for the record's composite (s_t, s_q) = (-1, -1), proved by the main file's own G1 script.
-/

open scoped ContDiff

namespace FPC1A6

theorem dust_euler_record_attractive_M1 {Phi xi : ℝ → ℝ → ℝ} (hP : Sm Phi) (hx : Sm xi) (t x : ℝ) :
    dt (vel (-1) (-1) xi) t x + vel (-1) (-1) xi t x * dx (vel (-1) (-1) xi) t x
      = dx (psiG (-1) (-1) Phi xi) t x - dx Phi t x := by
  rw [dust_euler hP hx (-1) (-1) (by norm_num)]; ring

end FPC1A6
