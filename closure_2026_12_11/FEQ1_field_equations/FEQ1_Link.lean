import FEQ1_FRW

/-!
# FEQ1_Link: link to the full-chain premises (block C)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The comparison uses the closed forms of block F (`FEQ1_FRW.lean`), the premises' charge relation
(`FPC1Full.charge_eq`) and the premises' own Einstein equation `efe` read through `frw_Gup`.
-/

noncomputable section
namespace FEQ1
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

variable {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## C: link to the full-chain premises -/

/-! ## helpers -/

/-- A10's charge density for the record's f, at unit lapse. -/
lemma nF_val {mu K : ℝ} {a τ : ℝ → ℝ} (t : ℝ) (ha : a t ≠ 0) :
    FPC1A10.nF (FPC1A10.fq mu K) a τ t = mu ^ 2 * (deriv τ t - 1) / K := by
  unfold FPC1A10.nF
  rw [FPC1A10.pd_taut (FPC1A10.jetF a τ t) (by simp [FPC1A10.jetF]) (FPC1A10.fq_hasDeriv mu K _)]
  simp only [FPC1A10.jetF, FPC1A10.fq', div_one]
  field_simp

/-- the premises' clock rate from the charge: tau' = 1 + K X B0 / (mu_c^2 a^3). -/
lemma premise_rate (Pr : FPC1Full.FullPremises) {t : ℝ} (ht : t ∈ Pr.I) :
    deriv Pr.tau t = 1 + 4 * Real.pi * Pr.G * (Pr.X * Pr.B0) / (Pr.μc ^ 2 * Pr.a t ^ 3) := by
  have hc := FPC1Full.charge_eq Pr ht
  have ha := Pr.a_pos t ht
  have hK := FPC1Full.K_pos Pr
  have hμ := Pr.μc_pos
  have hG := Pr.hG.ne'
  have hpi := Real.pi_pos.ne'
  rw [nF_val t ha.ne'] at hc
  rw [← hc]
  field_simp
  ring

lemma premise_rate_pos (Pr : FPC1Full.FullPremises) {t : ℝ} (ht : t ∈ Pr.I) : 0 < deriv Pr.tau t := by
  rw [premise_rate Pr ht]
  have ha := Pr.a_pos t ht
  have hK := FPC1Full.K_pos Pr
  have hμ := Pr.μc_pos
  have hX := Pr.toStaticPremises.X_nonneg
  have hB := Pr.B0_pos
  have : 0 ≤ 4 * Real.pi * Pr.G * (Pr.X * Pr.B0) / (Pr.μc ^ 2 * Pr.a t ^ 3) :=
    div_nonneg (mul_nonneg hK.le (mul_nonneg hX hB.le)) (by positivity)
  linarith

/-! ## C -/

/-- the clock's stiff remainder K (X B0)^2/(2 mu^2 a^6) of `FPC1Full.ClockFRWHolds` (density = pressure). -/
def stiff (Pr : FPC1Full.FullPremises) (t : ℝ) : ℝ :=
  4 * Real.pi * Pr.G * (Pr.X * Pr.B0) ^ 2 / (2 * Pr.μc ^ 2 * Pr.a t ^ 6)

/-- **C** on the premises' background (made smooth), with mu = mu_c and K = 4 pi G: the premises' scale factor and
clock form FRW data; the clock equation of (A) holds exactly (`clock_eq`); the metric equation of (A),
E_mn := G_mn + Lam g_mn + 4K Tm_mn, is NOT zero: its tt part equals 8 pi G (baryon density) - 8 pi G (stiff
remainder) + (8 pi G rho_L - Lam), its ii part a^2 (Lam - 8 pi G rho_L) - 8 pi G a^2 (stiff remainder), its
off-diagonal parts 0. So `efe` = (A)'s metric equation + baryon dust - the stiff remainder, with Lam = 8 pi G rho_L. -/
theorem premise_link (Pr : FPC1Full.FullPremises) (ha : ContDiffOn ℝ ∞ Pr.a Pr.I)
    (hτ : ContDiffOn ℝ ∞ Pr.tau Pr.I) (Lam gam : ℝ) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0) :
    FRWData Pr.I Pr.a Pr.tau ∧
    ∀ x ∈ frwU Pr.I,
      Etau Pr.μc (4 * Real.pi * Pr.G) (frwG Pr.a) (frwTau Pr.tau) x = 0 ∧
      EinG (frwG Pr.a) Lam 0 0 x +
          4 * (4 * Real.pi * Pr.G) * TmF Pr.μc gam (4 * Real.pi * Pr.G) W F (frwG Pr.a) (frwTau Pr.tau) lam0 0 0 x =
        8 * Real.pi * Pr.G * Pr.nb (x 0) - 8 * Real.pi * Pr.G * stiff Pr (x 0) +
          (8 * Real.pi * Pr.G * Pr.ρL (x 0) - Lam) ∧
      (∀ i : Fin 4, i ≠ 0 →
        EinG (frwG Pr.a) Lam i i x +
            4 * (4 * Real.pi * Pr.G) * TmF Pr.μc gam (4 * Real.pi * Pr.G) W F (frwG Pr.a) (frwTau Pr.tau) lam0 i i x =
          Pr.a (x 0) ^ 2 * (Lam - 8 * Real.pi * Pr.G * Pr.ρL (x 0)) -
            8 * Real.pi * Pr.G * Pr.a (x 0) ^ 2 * stiff Pr (x 0)) ∧
      (∀ m n : Fin 4, m ≠ n →
        EinG (frwG Pr.a) Lam m n x +
            4 * (4 * Real.pi * Pr.G) * TmF Pr.μc gam (4 * Real.pi * Pr.G) W F (frwG Pr.a) (frwTau Pr.tau) lam0 m n x
          = 0) := by
  have hK := FPC1Full.K_pos Pr
  have hμ := Pr.μc_pos
  have hG := Pr.hG.ne'
  have hpi := Real.pi_pos.ne'
  have hμ' := hμ.ne'
  have hD : FRWData Pr.I Pr.a Pr.tau :=
    ⟨Pr.I_open, ha, Pr.a_pos, hτ, fun t ht => premise_rate_pos Pr ht⟩
  refine ⟨hD, fun x hx => ?_⟩
  have hx0 : x 0 ∈ Pr.I := hx
  have hA := Pr.a_pos _ hx0
  have hA' := hA.ne'
  have hq := premise_rate Pr hx0
  have hnb : Pr.nb (x 0) = Pr.B0 / Pr.a (x 0) ^ 3 := by
    have := Pr.baryons _ hx0
    field_simp
    linarith
  -- the premises' Einstein equation, tt and ii parts, read through `frw_Gup` and block F
  have e00 : 3 * (deriv Pr.a (x 0) / Pr.a (x 0)) ^ 2 =
      8 * Real.pi * Pr.G * (Pr.ρL (x 0) + (Pr.B0 / Pr.a (x 0) ^ 3 + Pr.X * (Pr.B0 / Pr.a (x 0) ^ 3))) := by
    have h := Pr.efe x hx0 0 0
    rw [frw_Gup hD hx] at h
    simp only [frw_EinG hD 0 hx] at h
    simp [Fin.sum_univ_four, ELV1.FRW.giT, ELV1.FRW.TT, ELV1.FRW.u] at h
    linarith
  have eii : ∀ i : Fin 4, i ≠ 0 → 2 * Pr.a (x 0) * deriv (deriv Pr.a) (x 0) + deriv Pr.a (x 0) ^ 2 =
      8 * Real.pi * Pr.G * Pr.ρL (x 0) * Pr.a (x 0) ^ 2 := by
    intro i hi
    have h := Pr.efe x hx0 i i
    rw [frw_Gup hD hx] at h
    simp only [frw_EinG hD 0 hx] at h
    fin_cases i
    · exact absurd rfl hi
    all_goals
      simp [Fin.sum_univ_four, ELV1.FRW.giT, ELV1.FRW.TT, ELV1.FRW.u] at h
      field_simp at h
      linear_combination -h
  refine ⟨?_, ?_, fun i hi => ?_, fun m n hmn => ?_⟩
  · rw [frw_Etau_reduced hD _ _ hx]
    exact Pr.clock_eq _ hx0
  · rw [frw_EinG hD Lam hx, frw_Tm hD _ gam _ W F hx, hW0, hF0]
    simp only [ite_true]
    rw [e00, hq, hnb]
    unfold stiff
    field_simp
    ring
  · rw [frw_EinG hD Lam hx, frw_Tm hD _ gam _ W F hx, hW0, hF0]
    simp only [ite_true, hi, ite_false]
    rw [show -(2 * Pr.a (x 0) * deriv (deriv Pr.a) (x 0) + deriv Pr.a (x 0) ^ 2) =
      -(8 * Real.pi * Pr.G * Pr.ρL (x 0) * Pr.a (x 0) ^ 2) by rw [eii i hi], hq]
    unfold stiff
    field_simp
    ring
  · rw [frw_EinG hD Lam hx, frw_Tm hD _ gam _ W F hx]
    simp [hmn]

/-- C1 the premise structure's own witness meets the extra smoothness hypotheses of `premise_link`. -/
theorem premise_witness_smooth (SP : FPC1FS.StaticPremises) {ρ m μ : ℝ} (hρ : 0 < ρ) (hm : 0 < m) (hμ : 0 < μ) :
    ContDiffOn ℝ ∞ (FPC1Full.fullWitness SP hρ hm hμ).a (FPC1Full.fullWitness SP hρ hm hμ).I ∧
      ContDiffOn ℝ ∞ (FPC1Full.fullWitness SP hρ hm hμ).tau (FPC1Full.fullWitness SP hρ hm hμ).I := by
  have hX := SP.X_nonneg
  have cS : ContDiff ℝ ∞ (FPC1A13.Sw SP.G SP.X ρ m) := by unfold FPC1A13.Sw; fun_prop
  have cK : ContDiff ℝ ∞ (FPC1A13.Kw SP.G SP.X ρ m) := by unfold FPC1A13.Kw; fun_prop
  have hM := FPC1A13.Mw_pos hX hm
  constructor
  · intro t ht
    have hS := FPC1A13.Sw_pos SP.hG hρ (show FPC1A13.tbw SP.G SP.X ρ m < t from ht)
    refine ContDiffAt.contDiffWithinAt ?_
    show ContDiffAt ℝ ∞ (fun t => (FPC1A13.Mw SP.X m / ρ * FPC1A13.Sw SP.G SP.X ρ m t ^ 2) ^ (1 / 3 : ℝ)) t
    refine ContDiffAt.rpow_const_of_ne ?_ ?_
    · exact (contDiffAt_const.mul (cS.contDiffAt.pow 2))
    · positivity
  · intro t ht
    have hS := FPC1A13.Sw_pos SP.hG hρ (show FPC1A13.tbw SP.G SP.X ρ m < t from ht)
    refine ContDiffAt.contDiffWithinAt ?_
    show ContDiffAt ℝ ∞ (fun t => t - FPC1Full.c0w SP.G SP.X ρ m μ / FPC1A13.βw SP.G ρ *
      (FPC1A13.Kw SP.G SP.X ρ m t / FPC1A13.Sw SP.G SP.X ρ m t)) t
    exact contDiffAt_id.sub (contDiffAt_const.mul (cK.contDiffAt.div cS.contDiffAt hS.ne'))

/-- C2 on that witness, with Lam = 8 pi G rho (its constant rho_L), the tt part of (A)'s metric equation is not zero
at some point of the slab: the premise background is not a stationary point of (A) (A has no baryons). -/
theorem premise_witness_not_A (SP : FPC1FS.StaticPremises) {ρ m μ : ℝ} (hρ : 0 < ρ) (hm : 0 < m) (hμ : 0 < μ)
    (gam : ℝ) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0) :
    ∃ x ∈ frwU (FPC1Full.fullWitness SP hρ hm hμ).I,
      EinG (frwG (FPC1Full.fullWitness SP hρ hm hμ).a) (8 * Real.pi * SP.G * ρ) 0 0 x +
          4 * (4 * Real.pi * SP.G) * TmF μ gam (4 * Real.pi * SP.G) W F (frwG (FPC1Full.fullWitness SP hρ hm hμ).a)
            (frwTau (FPC1Full.fullWitness SP hρ hm hμ).tau) lam0 0 0 x ≠ 0 := by
  have hX := SP.X_nonneg
  have hG := SP.hG
  have hM := FPC1A13.Mw_pos hX hm
  have hb := FPC1A13.βw_pos hG hρ
  have htb := FPC1A13.tbw_neg hG hX hρ hm
  obtain ⟨-, hL⟩ := premise_link (FPC1Full.fullWitness SP hρ hm hμ) (premise_witness_smooth SP hρ hm hμ).1
    (premise_witness_smooth SP hρ hm hμ).2 (8 * Real.pi * SP.G * ρ) gam hW0 hF0
  by_contra hcon
  push_neg at hcon
  -- at every time of the slab the baryon density would equal the stiff remainder
  have key : ∀ t, FPC1A13.tbw SP.G SP.X ρ m < t →
      FPC1A13.aw SP.G SP.X ρ m t ^ 3 = 4 * Real.pi * SP.G * SP.X ^ 2 * m / (2 * μ ^ 2) := by
    intro t ht
    have hx := slab_pt (I := (FPC1Full.fullWitness SP hρ hm hμ).I) ht
    have h1 := (hL _ hx).2.1
    have h2 := hcon _ hx
    have hA := FPC1A13.aw_pos hG hX hρ hm ht
    have e : (8 * Real.pi * SP.G * (m / FPC1A13.aw SP.G SP.X ρ m t ^ 3) -
        8 * Real.pi * SP.G * (4 * Real.pi * SP.G * (SP.X * m) ^ 2 / (2 * μ ^ 2 * FPC1A13.aw SP.G SP.X ρ m t ^ 6)) +
        (8 * Real.pi * SP.G * ρ - 8 * Real.pi * SP.G * ρ)) = 0 := by
      have h1' : _ = _ := h1
      simp only [ite_true] at h1'
      rw [← h2]
      exact h1'.symm
    have hpi := Real.pi_pos
    have hA3 : 0 < FPC1A13.aw SP.G SP.X ρ m t ^ 3 := pow_pos hA 3
    set y := FPC1A13.aw SP.G SP.X ρ m t ^ 3 with hy
    have h6 : FPC1A13.aw SP.G SP.X ρ m t ^ 6 = y ^ 2 := by rw [hy]; ring
    rw [h6] at e
    have e3 : m / y - 4 * Real.pi * SP.G * (SP.X * m) ^ 2 / (2 * μ ^ 2 * y ^ 2) = 0 := by
      have h8 : (8 * Real.pi * SP.G) * (m / y - 4 * Real.pi * SP.G * (SP.X * m) ^ 2 / (2 * μ ^ 2 * y ^ 2)) = 0 := by
        linear_combination e
      rcases mul_eq_zero.1 h8 with h | h
      · exfalso; have : 0 < 8 * Real.pi * SP.G := by positivity
        linarith
      · exact h
    have hf : m / y - 4 * Real.pi * SP.G * (SP.X * m) ^ 2 / (2 * μ ^ 2 * y ^ 2) =
        (m / (2 * μ ^ 2 * y ^ 2)) * (2 * μ ^ 2 * y - 4 * Real.pi * SP.G * SP.X ^ 2 * m) := by
      field_simp
    rw [hf] at e3
    rcases mul_eq_zero.1 e3 with h | h
    · exfalso; have : 0 < m / (2 * μ ^ 2 * y ^ 2) := by positivity
      linarith
    · field_simp
      linarith
  have k0 := key 0 htb
  have k1 := key 1 (by linarith)
  rw [FPC1A13.aw_cube hX hρ hm] at k0 k1
  have hS0 := FPC1A13.Sw_pos hG hρ htb
  have hS1 := FPC1A13.Sw_pos (X := SP.X) (m := m) hG hρ (t := 1) (by linarith)
  have hsq : FPC1A13.Sw SP.G SP.X ρ m 0 ^ 2 = FPC1A13.Sw SP.G SP.X ρ m 1 ^ 2 := by
    have hc : FPC1A13.Mw SP.X m / ρ ≠ 0 := by positivity
    exact mul_left_cancel₀ hc (k0.trans k1.symm)
  have hS : FPC1A13.Sw SP.G SP.X ρ m 0 = FPC1A13.Sw SP.G SP.X ρ m 1 := by
    have := (sq_eq_sq₀ hS0.le hS1.le).1 hsq
    exact this
  unfold FPC1A13.Sw at hS
  have := Real.sinh_injective hS
  have : FPC1A13.βw SP.G ρ = 0 := by linarith
  exact hb.ne' this


end FEQ1
end
