/-
RAD1 certificate (2026-11-22). Lane closure_2026_11_22/RAD1_slow_sink_window.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies the finite-dimensional structure of Part 0 and two
algebraic identities of Part 1; no number or word of the lane rests on Lean alone.
  L1 equilibrium_forever: Lipschitz autonomous field, a global solution that is at an equilibrium at one time is at it
     at every time (Mathlib ODE_solution_unique_univ).
  L2 never_arrives: a solution that starts off an equilibrium never reaches it (forward or backward, finite time).
  L3 no_asymptotic_approach: with a conserved continuous energy, a solution cannot tend to a state of different energy.
  L4 cusp_arrival (sharpness): the non-Lipschitz field -2 sqrt x has the solution (1 - t)^2 that reaches 0 at t = 1.
  L5 deep energetics: E_W per unit held charge v^2/2, isothermal kinetic 3 v^2/4, difference -v^2/4; with the tail
     (E_W doubled) +v^2/4.
  L6 monopole power: 2 G b^2 S^2/(c^4 cp) at cp = c equals 2 G b^2 S^2/c^5, and equals that times c/cp in general.
-/
import Mathlib

open Filter Topology

namespace RAD1

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem L1_equilibrium_forever (V : E → E) (K : NNReal) (hV : LipschitzWith K V)
    (xs : E) (heq : V xs = 0) (f : ℝ → E) (hf : ∀ t, HasDerivAt f (V (f t)) t)
    (t1 : ℝ) (h1 : f t1 = xs) : ∀ t, f t = xs := by
  have hc : ∀ t, HasDerivAt (fun _ : ℝ => xs) (V ((fun _ : ℝ => xs) t)) t := by
    intro t
    simpa [heq] using (hasDerivAt_const t xs)
  have key := ODE_solution_unique_univ (v := fun _ => V) (s := fun _ => Set.univ) (K := K)
    (fun _ => hV.lipschitzOnWith) (fun t => ⟨hf t, Set.mem_univ _⟩)
    (fun t => ⟨hc t, Set.mem_univ _⟩) (t₀ := t1) h1
  intro t
  exact congrFun key t

theorem L2_never_arrives (V : E → E) (K : NNReal) (hV : LipschitzWith K V)
    (xs : E) (heq : V xs = 0) (f : ℝ → E) (hf : ∀ t, HasDerivAt f (V (f t)) t)
    (t0 : ℝ) (h0 : f t0 ≠ xs) : ∀ t, f t ≠ xs := by
  intro t ht
  exact h0 (L1_equilibrium_forever V K hV xs heq f hf t ht t0)

theorem L3_no_asymptotic_approach {X : Type*} [TopologicalSpace X] [T2Space X]
    (En : X → ℝ) (xs : X) (hE : ContinuousAt En xs) (f : ℝ → X)
    (hcons : ∀ t, En (f t) = En (f 0)) (hne : En (f 0) ≠ En xs) :
    ¬ Tendsto f atTop (𝓝 xs) := by
  intro hT
  have h1 : Tendsto (fun t => En (f t)) atTop (𝓝 (En xs)) := hE.tendsto.comp hT
  have h2 : Tendsto (fun t => En (f t)) atTop (𝓝 (En (f 0))) := by
    have : (fun t => En (f t)) = fun _ => En (f 0) := funext hcons
    rw [this]; exact tendsto_const_nhds
  exact hne (tendsto_nhds_unique h2 h1)

theorem L4_cusp_arrival :
    (∀ t ∈ Set.Icc (0 : ℝ) 1,
      HasDerivAt (fun t : ℝ => (1 - t) ^ 2) (-2 * Real.sqrt ((1 - t) ^ 2)) t) ∧
    ((fun t : ℝ => (1 - t) ^ 2) 0 = 1) ∧ ((fun t : ℝ => (1 - t) ^ 2) 1 = 0) ∧
    (-2 * Real.sqrt (0 : ℝ) = 0) := by
  refine ⟨?_, by norm_num, by norm_num, by simp⟩
  intro t ht
  have h1 : 0 ≤ 1 - t := by linarith [ht.2]
  have hl : HasDerivAt (fun t : ℝ => 1 - t) (-1) t := by
    simpa using (hasDerivAt_id t).const_sub (1 : ℝ)
  have hd := hl.fun_pow 2
  have e : (↑(2 : ℕ) * (1 - t) ^ (2 - 1) * (-1 : ℝ)) = -2 * (1 - t) := by norm_num
  rw [e] at hd
  have hs : Real.sqrt ((1 - t) ^ 2) = 1 - t := Real.sqrt_sq h1
  rw [hs]
  exact hd

theorem L5_deep_energetics (v G r : ℝ) (hG : G ≠ 0) (hr : r ≠ 0) (hv : v ≠ 0) :
    (v ^ 4 / (8 * Real.pi * G * r ^ 2)) / (v ^ 2 / (4 * Real.pi * G * r ^ 2)) = v ^ 2 / 2 ∧
    (3 / 2 : ℝ) * (v ^ 2 / 2) = 3 * v ^ 2 / 4 ∧
    v ^ 2 / 2 - 3 * v ^ 2 / 4 = -(v ^ 2 / 4) ∧
    2 * (v ^ 2 / 2) - 3 * v ^ 2 / 4 = v ^ 2 / 4 := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  refine ⟨?_, by ring, by ring, by ring⟩
  field_simp
  ring

theorem L6_monopole_power (G b S c cp : ℝ) (hc : c ≠ 0) (hcp : cp ≠ 0) :
    2 * G * b ^ 2 * S ^ 2 / (c ^ 4 * c) = 2 * G * b ^ 2 * S ^ 2 / c ^ 5 ∧
    2 * G * b ^ 2 * S ^ 2 / (c ^ 4 * cp) = (2 * G * b ^ 2 * S ^ 2 / c ^ 5) * (c / cp) := by
  constructor
  · ring
  · field_simp

end RAD1
