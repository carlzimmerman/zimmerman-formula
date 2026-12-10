import FPC1_A12

/-!
FPC1 addendum A12 (JEANS), MUTATE twin J-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only;
adopts nothing; changes no gate word. Imports the main file's olean; every definition is the main file's.
Planted error: the opposite of J4 `jeans_locked` (Jeans wavenumber mu for every N0 > 0): a crossover that depends on
the background charge, k^2 < mu^2 + K N0, claimed from the main file's own theorem.
-/

open FPC1A6

namespace FPC1A12

theorem jeans_locked_N0_M3 {chi0 : ℝ → ℝ → ℝ} (hc : Sm chi0) (hchi : ∀ t x, dx (dx chi0) t x = 0)
    (st K mu c P0 rhob k : ℝ) (hst : st ^ 2 = 1) (hK : 0 < K) (hmu : mu ≠ 0)
    (hN : 0 < N0bg st K mu c P0) (hk : k ≠ 0) (hkmu : k ^ 2 ≠ mu ^ 2) :
    (∃ γ A1 A2 B1 B2 : ℝ, γ ≠ 0 ∧ ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0) ∧
        ∀ t x, deriv (fun eps => resC st 1 K mu (pert st c P0 rhob 1 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0
          ∧ deriv (fun eps => resP st 1 K mu (pert st c P0 rhob 1 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0)
      ↔ k ^ 2 < mu ^ 2 + K * N0bg st K mu c P0 :=
  jeans_locked hc hchi st K mu c P0 rhob k hst hK hmu hN hk hkmu

end FPC1A12
