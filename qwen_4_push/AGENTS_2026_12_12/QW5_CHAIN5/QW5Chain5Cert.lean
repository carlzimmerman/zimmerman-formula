import QW5Chain5Fields
import Unheld
import Bridge

/-!
# QW5Chain5Cert — A6: the certificate applies at every tau of the continuation

Lane QW5_CHAIN5, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2.

The moving equations supply the certificate's STRUCTURAL rows at every tau, with no extra input:

  H2 (signed law + cap)  from the def's signed law and cap, with p := (Q-C)/u^2, u = x (1-s);
  H3 (radial equation)   from the refined constraint at u = x (1-s) (A5, `h3_at_s`), b = eta x;
  H1 (C^2)               from the class regularity of the carrier at every tau (the record's own
                         CLASS-REGULARITY row).

The DATA rows are carried per tau and printed: q <= Q, C antitone in s, C(1/25) >= 0, Q(0) = T-1,
the numeric grid bounds and the H6 definition of f. Then `Astra63.Bridge.spherical` gives
`99/100 <= f tau` at EVERY tau in the continuation -- not only at tau = 0.
-/

noncomputable section

namespace QW5Chain5

open Set Filter

/-- The slice fields in the certificate's own variable `s`: `Cs tau s = C tau (x (1 - s))`,
`Qs tau s = Q tau (x (1 - s))`, and `ps tau s = (Q - C)/u^2` at `u = x (1 - s)` (the physical
polarization, which is exactly what `Bridge.spherical`'s H2 normalises). -/
def Cs (C : ℝ → ℝ → ℝ) (x : ℝ) (τ : ℝ) : ℝ → ℝ := fun s => C τ (x * (1 - s))
def Qs (Q : ℝ → ℝ → ℝ) (x : ℝ) (τ : ℝ) : ℝ → ℝ := fun s => Q τ (x * (1 - s))
def ps (Q C : ℝ → ℝ → ℝ) (x : ℝ) (τ : ℝ) : ℝ → ℝ :=
  fun s => (Q τ (x * (1 - s)) - C τ (x * (1 - s))) / (x * (1 - s)) ^ 2

/-- Membership transfer: `s` in the certificate interval `[0, 1/25]` is `u = x (1-s)` in
`[24x/25, x]`. -/
theorem mem_u_of_mem_J {x s : ℝ} (hx : 0 < x) (hs : s ∈ J) : x * (1 - s) ∈ Icc (24 / 25 * x) x := by
  constructor
  · nlinarith [hs.1, hs.2, hx]
  · nlinarith [hs.1, hx]

/-- `1 - s` is positive on the certificate interval. -/
theorem one_sub_pos {s : ℝ} (hs : s ∈ J) : 0 < 1 - s := by
  have := hs.2
  linarith

/-- **A6 (one tau).** The certificate at a single tau of the continuation: the structural rows come
from the moving equations, the data rows are hypotheses, and `Astra63.Bridge.spherical` yields
`99/100 <= f`. -/
theorem certificate_at_tau
    {x eta b T q f : ℝ} {Q C : ℝ → ℝ → ℝ} {τ : ℝ}
    (hx : 0 < x) (hbx : b = eta * x)
    (hC : ContDiff ℝ 2 (C τ))
    (hconstraint : ∀ u ∈ Icc (24 / 25 * x) x,
      deriv (deriv (C τ)) u - 2 * deriv (C τ) u / u
        = -eta ^ 2 * (Q τ u - C τ u) / (1 - |(Q τ u - C τ u) / u ^ 2|))
    (hcap : ∀ u ∈ Icc (24 / 25 * x) x, |(Q τ u - C τ u) / u ^ 2| < 1)
    (h4a : ∀ s ∈ J, q ≤ Q τ (x * (1 - s)))
    (h4b : AntitoneOn (Cs C x τ) J)
    (h4c : 0 ≤ C τ (x * (1 - 1 / 25)))
    (hQ0 : Q τ x = T - 1)
    (hb : 200 ≤ b) (hx112 : 112 ≤ x) (ht : 119 ≤ T) (hq : q ≤ 120)
    (hgap : T - 1 - q ≤ 104 / 100)
    (h6 : (1 - f) * T * (1 - |(Q τ x - C τ x) / x ^ 2|)
      = (Q τ x - C τ x) / x ^ 2 * x ^ 2) :
    99 / 100 ≤ f := by
  have hne : ∀ s ∈ J, x * (1 - s) ≠ 0 := by
    intro s hs
    exact mul_ne_zero hx.ne' (one_sub_pos hs).ne'
  have hd : ∀ y, DifferentiableAt ℝ (C τ) y := fun y => hC.differentiable (by norm_num) y
  have hd2 : ∀ y, DifferentiableAt ℝ (deriv (C τ)) y := by
    have h1 : ContDiff ℝ 1 (deriv (C τ)) := hC.deriv'
    exact fun y => h1.differentiable (by norm_num) y
  -- H1: the composite is C^2 at each s of the certificate interval
  have h1 : ∀ s ∈ J, ContDiffAt ℝ 2 (Cs C x τ) s := by
    intro s hs
    have haff : ContDiff ℝ 2 (fun y : ℝ => x * (1 - y)) := by fun_prop
    exact hC.comp_contDiffAt s (haff.contDiffAt)
  -- H2: signed law and cap
  have h2a : ∀ s ∈ J, ps Q C x τ s * x ^ 2 * (1 - s) ^ 2 = Qs Q x τ s - Cs C x τ s := by
    intro s hs
    have hs1 : 1 - s ≠ 0 := (one_sub_pos hs).ne'
    have hxe : x ≠ 0 := hx.ne'
    simp only [ps, Qs, Cs]
    field_simp
  have h2b : ∀ s ∈ J, |ps Q C x τ s| < 1 := by
    intro s hs
    have hcu := hcap (x * (1 - s)) (mem_u_of_mem_J hx hs)
    simpa only [ps, show x ^ 2 * (1 - s) ^ 2 = (x * (1 - s)) ^ 2 by ring] using hcu
  have h2 : ∀ s ∈ J, ps Q C x τ s * x ^ 2 * (1 - s) ^ 2 = Qs Q x τ s - Cs C x τ s ∧
      |ps Q C x τ s| < 1 := fun s hs => ⟨h2a s hs, h2b s hs⟩
  -- H3: the radial equation, from the refined constraint (A5)
  have h3 : ∀ s ∈ J, deriv (deriv (Cs C x τ)) s + 2 * deriv (Cs C x τ) s / (1 - s)
      = -b ^ 2 * (Qs Q x τ s - Cs C x τ s) / (1 - |ps Q C x τ s|) := by
    intro s hs
    have hs1 : 1 - s ≠ 0 := (one_sub_pos hs).ne'
    have hCu := hconstraint (x * (1 - s)) (mem_u_of_mem_J hx hs)
    have h := h3_at_s (C := C τ) (Q := Q τ) hx.ne' hd hd2 hbx s hs1 hCu
    change deriv (deriv (fun y => C τ (x * (1 - y)))) s
        + 2 * deriv (fun y => C τ (x * (1 - y))) s / (1 - s)
      = -b ^ 2 * (Q τ (x * (1 - s)) - C τ (x * (1 - s)))
          / (1 - |(Q τ (x * (1 - s)) - C τ (x * (1 - s))) / (x * (1 - s)) ^ 2|)
    exact h
  -- H5a: Q(0) = T - 1 at s = 0
  have hQ0' : Qs Q x τ 0 = T - 1 := by simpa [Qs] using hQ0
  exact Astra63.Bridge.spherical h1 h2 h3 ⟨h4a, h4b, h4c⟩
    ⟨hQ0', hb, hx112, ht, hq, hgap⟩ (by simpa [ps] using h6)

/-- **A6 (every tau).** The certificate applies at every tau of the continuation. The moving
equations (as the frozen statement writes them) supply H2 and H3 at each tau; the carrier's class
regularity supplies H1; the data rows are the printed per-tau hypotheses. -/
theorem certificate_on_continuation
    {eps x eta b q : ℝ} {Qm : ℝ → ℝ} {Q V C : ℝ → ℝ → ℝ} {T f : ℝ → ℝ}
    (_heps : 0 < eps) (hx : 0 < x) (hbx : b = eta * x)
    (hfields : MovingFields eps Qm eta (24 / 25 * x) x Q V C)
    (hC : ∀ τ ∈ Ico 0 eps, ContDiff ℝ 2 (C τ))
    (h4a : ∀ τ ∈ Ico 0 eps, ∀ s ∈ J, q ≤ Q τ (x * (1 - s)))
    (h4b : ∀ τ ∈ Ico 0 eps, AntitoneOn (Cs C x τ) J)
    (h4c : ∀ τ ∈ Ico 0 eps, 0 ≤ C τ (x * (1 - 1 / 25)))
    (hQ0 : ∀ τ ∈ Ico 0 eps, Q τ x = T τ - 1)
    (hb : 200 ≤ b) (hx112 : 112 ≤ x) (ht : ∀ τ ∈ Ico 0 eps, 119 ≤ T τ)
    (hq : q ≤ 120) (hgap : ∀ τ ∈ Ico 0 eps, T τ - 1 - q ≤ 104 / 100)
    (h6 : ∀ τ ∈ Ico 0 eps,
      (1 - f τ) * T τ * (1 - |(Q τ x - C τ x) / x ^ 2|) = (Q τ x - C τ x) / x ^ 2 * x ^ 2) :
    ∀ τ ∈ Ico 0 eps, 99 / 100 ≤ f τ := by
  obtain ⟨_, _, _, _, hconstr, hcap⟩ := hfields
  intro τ hτ
  exact certificate_at_tau hx hbx (hC τ hτ) (hconstr τ hτ) (hcap τ hτ)
    (h4a τ hτ) (h4b τ hτ) (h4c τ hτ) (hQ0 τ hτ) hb hx112 (ht τ hτ) hq (hgap τ hτ) (h6 τ hτ)

/-- **A6 (composed with the def).** From the frozen (refined) statement at the certificate's
annulus and the per-tau data rows, the certificate's conclusion holds on SOME `[0, eps)`: the motion
side closes for every `tau` in the continuation, not only at `tau = 0`. -/
theorem exists_certified_on_continuation
    {x eta b q : ℝ} {Qm : ℝ → ℝ} {T f : ℝ → ℝ}
    (hb : 200 ≤ b) (hx112 : 112 ≤ x) (hq : q ≤ 120) (hbx : b = eta * x)
    (ht : ∀ τ, 119 ≤ T τ) (hgap : ∀ τ, T τ - 1 - q ≤ 104 / 100)
    (hcert : ∃ eps : ℝ, 0 < eps ∧ ∃ Q V C : ℝ → ℝ → ℝ,
      MovingFields eps Qm eta (24 / 25 * x) x Q V C ∧
      (∀ τ ∈ Ico 0 eps, ContDiff ℝ 2 (C τ) ∧ (∀ s ∈ J, q ≤ Q τ (x * (1 - s))) ∧
        AntitoneOn (Cs C x τ) J ∧ 0 ≤ C τ (x * (1 - 1 / 25)) ∧ Q τ x = T τ - 1 ∧
        (1 - f τ) * T τ * (1 - |(Q τ x - C τ x) / x ^ 2|)
          = (Q τ x - C τ x) / x ^ 2 * x ^ 2)) :
    ∃ eps : ℝ, 0 < eps ∧ ∀ τ ∈ Ico 0 eps, 99 / 100 ≤ f τ := by
  have hx : 0 < x := by linarith
  obtain ⟨eps, heps, Q, V, C, hfields, hrows⟩ := hcert
  exact ⟨eps, heps, certificate_on_continuation heps hx hbx hfields
    (fun τ hτ => (hrows τ hτ).1) (fun τ hτ => (hrows τ hτ).2.1)
    (fun τ hτ => (hrows τ hτ).2.2.1) (fun τ hτ => (hrows τ hτ).2.2.2.1)
    (fun τ hτ => (hrows τ hτ).2.2.2.2.1) hb hx112 (fun τ _ => ht τ) hq (fun τ _ => hgap τ)
    (fun τ hτ => (hrows τ hτ).2.2.2.2.2)⟩

#print axioms mem_u_of_mem_J
#print axioms one_sub_pos
#print axioms certificate_at_tau
#print axioms certificate_on_continuation
#print axioms exists_certified_on_continuation

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
