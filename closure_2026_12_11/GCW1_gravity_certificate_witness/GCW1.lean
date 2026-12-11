import GRAVCERT

/-!
# GCW1: the gravity certificate shown non-vacuous

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Lane GCW1 (criteria `FROZEN_CRITERIA.md`). Imports lane GRAVCERT unedited and builds models of its premise structure
`GRAVCERT.GravPremises`:

* `mkGrav`: a `GravPremises` over any `FPC1Full.FullPremises` from free black-hole data, with the gravitational
  Euler-Lagrange expression taken to be the Einstein expression of the cited premise (`canonEL`).
* W1 `gravPremises_nonempty`: a model on each footing, on FPC1 A16's own `fullWitness` (A13's dust + Lambda
  background on (tb, inf) with tb < 0, the explicit clock, the measured share X = 541/100).
* W2 `gravity_certified_nonvacuous`: the master theorem's conclusion holds for that model.
* W3 `bh_extension_free`: the black-hole data constrain nothing in the chain.
* W4 `hilbert_canon` and `hilbert_unique_on_chart`: what the one cited premise (Carroll 4.66) fixes.
* W5 `gravPremises_law_on`: a model whose `F` (and `W`) is the record's law function `x - log (1 + x)`, not zero.

Non-vacuity is consistency: the premise list has a model. It is not evidence that nature satisfies the premises.
The certificate stays conditional; Lean does not derive the Einstein expression from the action integral.
-/

open Real Set

namespace GCW1

noncomputable section

/-- The Einstein expression of the cited premise `HilbertVariationAll` (Carroll 4.66) on the PG chart. -/
def canonEL (s M Lam K : ℝ) : Fin 4 → Fin 4 → BHS1.A5.X → ℝ :=
  fun m n x => BHS1.A6.Sg (BHS1.A6.j0 (BHS1.A5.vS s M Lam) x).G *
    BHS1.A5.Ein (BHS1.A5.vS s M Lam) Lam m n x / (4 * K)

/-- A `GravPremises` over the full premises `F` with free black-hole data; `ELgrav` is `canonEL` at `K = 4 pi G`. -/
def mkGrav (F : FPC1Full.FullPremises) (Mbh : ℝ) (hM : 0 < Mbh) (Lam : ℝ) (hL : 0 ≤ Lam) (s : ℝ)
    (hs : s ^ 2 = 1) (muK : ℝ) (hmu : 0 ≤ muK) (gam : ℝ) (W Fl : ℝ → ℝ) (dF0 : ℝ) (hW0 : W 0 = 0)
    (hW : HasDerivAt W 0 0) (hF0 : Fl 0 = 0) (hF : HasDerivAt Fl dF0 0) : GRAVCERT.GravPremises where
  toFullPremises := F
  Mbh := Mbh
  Mbh_pos := hM
  Lam := Lam
  Lam_nonneg := hL
  s := s
  s_sq := hs
  muK := muK
  muK_nonneg := hmu
  gam := gam
  W := W
  F := Fl
  dF0 := dF0
  W_deriv := hW
  W_zero := hW0
  F_deriv := hF
  F_zero := hF0
  ELgrav := canonEL s Mbh Lam (4 * π * F.G)
  hilbert := fun _ _ _ _ => rfl

/-- **W1, a model on each footing**, on FPC1 A16's own `fullWitness` (rho = m = mu = 1, A16's placeholder numbers),
    with the black-hole data Mbh = 1, Lambda = 0, s = 1, muK = 0, gam = 0 and the law-off functions W = F = 0. -/
theorem gravPremises_nonempty (f : DRV1.Footing) :
    ∃ P : GRAVCERT.GravPremises, P.footing = f ∧ P.X = 541 / 100 ∧ 0 < P.Mbh ∧ 0 ≤ P.Lam ∧ 0 < P.B0 ∧
      (∃ tb : ℝ, tb < 0 ∧ P.I = Ioi tb) ∧
      ∃ SP : FPC1FS.StaticPremises, P.toFullPremises =
        FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos := by
  obtain ⟨SP, hf⟩ := FPC1FS.static_consistent f
  refine ⟨mkGrav (FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos)
    1 one_pos 0 le_rfl 1 (by norm_num) 0 le_rfl 0 (fun _ => 0) (fun _ => 0) 0 rfl (hasDerivAt_const _ _) rfl
    (hasDerivAt_const _ _), hf, ?_, one_pos, le_rfl, one_pos, ?_, SP, rfl⟩
  · exact SP.X_measured
  · exact ⟨_, FPC1A13.tbw_neg SP.hG SP.X_nonneg one_pos one_pos, rfl⟩

/-- **W2, the certificate is non-vacuous**: on each footing there is a model for which the whole conclusion of
    `GRAVCERT.gravity_certified` holds. -/
theorem gravity_certified_nonvacuous (f : DRV1.Footing) :
    ∃ P : GRAVCERT.GravPremises, P.footing = f ∧
      (GRAVCERT.PremiseList P ∧ GRAVCERT.ClassicalAnchors P ∧ GRAVCERT.BHChart P ∧ GRAVCERT.BHObservables P ∧
        GRAVCERT.WeakFieldLaw P ∧ GRAVCERT.HorizonChart P ∧ GRAVCERT.Boundary P) := by
  obtain ⟨P, hf, -⟩ := gravPremises_nonempty f
  exact ⟨P, hf, GRAVCERT.gravity_certified P⟩

/-- **W3, the black-hole extension constrains nothing in the chain**: over every `FullPremises` and every admissible
    hole datum there is a `GravPremises` with exactly these data. -/
theorem bh_extension_free (F : FPC1Full.FullPremises) (Mbh : ℝ) (hM : 0 < Mbh) (Lam : ℝ) (hL : 0 ≤ Lam)
    (s : ℝ) (hs : s ^ 2 = 1) (muK : ℝ) (hmu : 0 ≤ muK) (gam : ℝ) (W Fl : ℝ → ℝ) (dF0 : ℝ)
    (hW0 : W 0 = 0) (hW : HasDerivAt W 0 0) (hF0 : Fl 0 = 0) (hF : HasDerivAt Fl dF0 0) :
    ∃ P : GRAVCERT.GravPremises, P.toFullPremises = F ∧ P.Mbh = Mbh ∧ P.Lam = Lam ∧ P.s = s ∧
      P.muK = muK ∧ P.gam = gam ∧ P.W = W ∧ P.F = Fl ∧ P.dF0 = dF0 :=
  ⟨mkGrav F Mbh hM Lam hL s hs muK hmu gam W Fl dF0 hW0 hW hF0 hF,
    rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

/-- **W4 (a)**: the Einstein expression satisfies the cited premise, for every `s`, `M`, `Lam`, `K`. -/
theorem hilbert_canon (s M Lam K : ℝ) :
    GRAVCERT.Horizon.HilbertVariationAll s M Lam K
      (fun m n x => BHS1.A6.Sg (BHS1.A6.j0 (BHS1.A5.vS s M Lam) x).G *
        BHS1.A5.Ein (BHS1.A5.vS s M Lam) Lam m n x / (4 * K)) :=
  fun _ _ _ _ => rfl

/-- **W4 (b)**: any two `ELgrav` satisfying the cited premise agree at every point of `D6 Uall`. -/
theorem hilbert_unique_on_chart (s M Lam K : ℝ) (E1 E2 : Fin 4 → Fin 4 → BHS1.A5.X → ℝ)
    (h1 : GRAVCERT.Horizon.HilbertVariationAll s M Lam K E1)
    (h2 : GRAVCERT.Horizon.HilbertVariationAll s M Lam K E2) :
    ∀ x ∈ BHS1.A6.D6 GRAVCERT.Horizon.Uall, ∀ m n, E1 m n x = E2 m n x := by
  intro x hx m n
  rw [h1 x hx m n, h2 x hx m n]

/-- the record's law function `J(x) = x - log (1 + x)` (BHS1 `lawJ_deriv_zero`) -/
def lawJ : ℝ → ℝ := fun x => x - Real.log (1 + x)

lemma lawJ_zero : lawJ 0 = 0 := by simp [lawJ]

lemma lawJ_hasDeriv : HasDerivAt lawJ 0 0 := BHS1.lawJ_deriv_zero

lemma lawJ_one_ne : lawJ 1 ≠ 0 := by
  intro h1
  have h := Real.log_two_lt_d9
  simp only [lawJ] at h1
  have e : (1 : ℝ) + 1 = 2 := by norm_num
  rw [e] at h1
  linarith

/-- **W5, a model with the law on**: on each footing a `GravPremises` whose `F` (and `W`) is the record's law
    function `x - log (1 + x)`, with `dF0 = 0`, and this `F` is not the zero function. -/
theorem gravPremises_law_on (f : DRV1.Footing) :
    ∃ P : GRAVCERT.GravPremises, P.footing = f ∧ P.X = 541 / 100 ∧
      P.F = (fun x => x - Real.log (1 + x)) ∧ P.W = (fun x => x - Real.log (1 + x)) ∧ P.dF0 = 0 ∧
      P.F ≠ (fun _ => 0) := by
  obtain ⟨SP, hf⟩ := FPC1FS.static_consistent f
  refine ⟨mkGrav (FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos)
    1 one_pos 0 le_rfl 1 (by norm_num) 0 le_rfl 0 lawJ lawJ 0 lawJ_zero lawJ_hasDeriv lawJ_zero
    lawJ_hasDeriv, hf, SP.X_measured, rfl, rfl, rfl, ?_⟩
  intro h
  exact lawJ_one_ne (congrFun h 1)

end

end GCW1
