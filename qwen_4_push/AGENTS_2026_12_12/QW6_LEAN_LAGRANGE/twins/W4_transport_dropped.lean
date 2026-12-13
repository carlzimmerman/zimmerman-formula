import QW6LagInverse

/-! Twin W4: E1 with the label velocity dropped. The mutation claims `Q_tau = 0` (no transport),
which is what the Eulerian form would give if `Lambda_tau` were zero. Fails on content. -/

open Set Filter
open QW6Lag

example {Qm : ℝ → ℝ} {Λ : ℝ → ℝ → ℝ} {u tau Qm' LamU LamT V J : ℝ}
    (hQm : HasDerivAt Qm Qm' (Λ tau u))
    (hLamU : HasDerivAt (Λ tau) LamU u)
    (hLamT : HasDerivAt (fun s => Λ s u) LamT tau)
    (hJ : J ≠ 0) (hT : LamT = -(V / J)) (hU : LamU = 1 / J) :
    HasDerivAt (fun s => Qm (Λ s u)) 0 tau := by
  have h := e1_of_lagrangian hQm hLamU hLamT hJ hT hU
  simpa using h

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
