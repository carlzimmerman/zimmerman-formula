import DRV1.Spine
import DRV1.Rules

/-!
# FPC1 — one machine-checked chain from labelled principles plus measured data

Lane FPC1 (closure_2026_12_10/FPC1_first_principles_chain/FROZEN_CRITERIA.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED on the gate card.
Footings (canonical / alt) are never pooled. The cold component is cold dark energy.

Inputs of the chain (every one is a named field or hypothesis, never a Lean `axiom`):
* POSTULATE (cap principle): the field's excess over Newton, g_d = g - g_N, adds in inverse with the scale:
  1/g_d = 1/g + 1/a0 (RSM1's rigid-span reading; closure_2026_12_07/RSM1).
* POSTULATE (AQUAL class): the static sector is AQUAL, flux mu_q(g/a0) g, Lagrangian F_q with F_q'(x^2) = mu_q(x),
  F_q continuous on [0, inf), F_q 0 = 0.
* POSTULATE (vacuum principle, KFP1's premise A): there is a length L with G rho L = c^2 / L (one steradian) and
  c^2 = 2 a0 L. It is EXACTLY as strong as kappa = 1/2 (T4 converse; KFP1 `T6_premise_iff_half`).
* DRV1's system and background postulates (P2-P4 via `StaticSphere` / `CapSphere`, P9-P10 via `Background`),
  and the screen P14 (radius form).
* measured data: G, c, H0, Omega_L, X (an initial condition, 5.41), L* (a coupling of the action's stiffness term).

Outputs: the law's form (T1), mu (T2), F (T3), kappa = 1/2 from the vacuum postulate (T4, T5), and DRV1's headline
theorems through one structure (T6). T7 shows that nothing else in the chain fixes kappa, X or L*.
-/

open Filter Topology Real Set

namespace FPC1

open DRV1

/-! ## T1: the law from the cap principle (re-proof of RSM1's cap identities) -/

/-- T1: with g_d = g - g_N, the cap 1/g_d = 1/g + 1/a0 (g_d > 0) is equivalent to rule 4's law -/
theorem T1_cap_iff_law {g a0 gN : ℝ} (hg : 0 < g) (ha : 0 < a0) :
    (0 < g - gN ∧ 1 / (g - gN) = 1 / g + 1 / a0) ↔ gN = g ^ 2 / (a0 + g) := by
  have hag : 0 < a0 + g := by linarith
  constructor
  · rintro ⟨hd, h⟩
    have h2 : g - gN = g * a0 / (a0 + g) := by
      have : 1 / g + 1 / a0 = (a0 + g) / (g * a0) := by
        rw [div_add_div _ _ hg.ne' ha.ne']; ring
      rw [this] at h
      have := congrArg (fun t => 1 / t) h
      simp only [one_div_one_div] at this
      rw [this]; field_simp
    have : gN = g - g * a0 / (a0 + g) := by linarith
    rw [this]; field_simp; ring
  · intro h
    have h2 : g - gN = g * a0 / (a0 + g) := by rw [h]; field_simp; ring
    rw [h2]
    refine ⟨by positivity, ?_⟩
    field_simp

/-- T1: under the cap the excess is strictly below the scale, g_d < a0 -/
theorem T1_cap_below {g a0 gN : ℝ} (hg : 0 < g) (ha : 0 < a0) (h : gN = g ^ 2 / (a0 + g)) :
    g - gN < a0 := by
  have hag : 0 < a0 + g := by linarith
  have h2 : g - gN = g * a0 / (a0 + g) := by rw [h]; field_simp; ring
  rw [h2, div_lt_iff₀ hag]; nlinarith

/-- T1: the cap's g * g_d = a0 * g_N (RSM1) -/
theorem T1_cap_product {g a0 gN : ℝ} (hg : 0 < g) (ha : 0 < a0) (h : gN = g ^ 2 / (a0 + g)) :
    g * (g - gN) = a0 * gN := by
  have hag : 0 < a0 + g := by linarith
  rw [h]; field_simp; ring

/-- T1: the nu form, g = nu(g_N/a0) g_N, through DRV1's `law_iff_nu` -/
theorem T1_cap_nu {g a0 gN : ℝ} (hg : 0 < g) (ha : 0 < a0)
    (hcap : 0 < g - gN ∧ 1 / (g - gN) = 1 / g + 1 / a0) : g = nuB (gN / a0) * gN := by
  have h := (T1_cap_iff_law hg ha).1 hcap
  have hgN : 0 < gN := by rw [h]; exact div_pos (pow_pos hg 2) (by linarith)
  exact (law_iff_nu ha hg hgN).1 h.symm

/-! ## T2: the response function is forced -/

/-- POSTULATE (cap principle) for an AQUAL response mu_q at scale a0: for every g > 0, the AQUAL flux relation
    g_N = mu_q(g/a0) g leaves an excess g_d = g - g_N with 0 < g_d and 1/g_d = 1/g + 1/a0. -/
def CapPrinciple (μq : ℝ → ℝ) (a0 : ℝ) : Prop :=
  ∀ g : ℝ, 0 < g → 0 < g - μq (g / a0) * g ∧ 1 / (g - μq (g / a0) * g) = 1 / g + 1 / a0

/-- T2: any response obeying the cap principle is mu(x) = x/(1 + x) = DRV1.muB on x > 0 -/
theorem T2_mu_forced {μq : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) (hcap : CapPrinciple μq a0) :
    ∀ x : ℝ, 0 < x → μq x = muB x := by
  intro x hx
  have hg : 0 < x * a0 := mul_pos hx ha
  have h := (T1_cap_iff_law hg ha).1 (hcap (x * a0) hg)
  have hxa : x * a0 / a0 = x := by field_simp
  rw [hxa] at h
  have h1x : 0 < 1 + x := by linarith
  unfold muB
  have key : μq x * (x * a0) * (a0 + x * a0) = (x * a0) ^ 2 := by
    rw [h]; field_simp
  have hne : x * a0 ≠ 0 := hg.ne'
  have : μq x * (1 + x) = x := by
    have e : μq x * (x * a0) * (a0 + x * a0) = (μq x * (1 + x)) * (x * a0 * a0) := by ring
    have e2 : (x * a0) ^ 2 = x * (x * a0 * a0) := by ring
    rw [e, e2] at key
    exact mul_right_cancel₀ (by positivity) key
  field_simp; linarith

/-- the converse: DRV1.muB satisfies the cap principle (the principle is not vacuous) -/
theorem muB_cap {a0 : ℝ} (ha : 0 < a0) : CapPrinciple muB a0 := by
  intro g hg
  have hag : 0 < a0 + g := by linarith
  have e : muB (g / a0) * g = g ^ 2 / (a0 + g) := by unfold muB; field_simp
  rw [e]
  exact (T1_cap_iff_law hg ha).2 rfl

/-! ## T3: the Lagrangian is forced -/

/-- DRV1.F at 0 -/
theorem F_zero : F 0 = 0 := by simp [F]

/-- DRV1.F is continuous (everywhere; in particular on [0, inf)) -/
theorem F_continuous : Continuous F := by
  unfold F
  refine (continuous_id.sub (continuous_const.mul Real.continuous_sqrt)).add
    (continuous_const.mul ((continuous_const.add Real.continuous_sqrt).log ?_))
  intro s; show (1 : ℝ) + Real.sqrt s ≠ 0; positivity

/-- DRV1's `F_hasDeriv` written with muB: F'(s) = muB(sqrt s) -/
theorem F_hasDeriv_muB {s : ℝ} (hs : 0 < s) : HasDerivAt F (muB (Real.sqrt s)) s := F_hasDeriv hs

/-- T3: a Lagrangian continuous on [0, inf), vanishing at 0, with F_q'(s) = muB(sqrt s) on (0, inf), is DRV1.F -/
theorem T3_F_forced {Fq : ℝ → ℝ} (hc : ContinuousOn Fq (Ici 0)) (h0 : Fq 0 = 0)
    (hd : ∀ s : ℝ, 0 < s → HasDerivAt Fq (muB (Real.sqrt s)) s) : ∀ s : ℝ, 0 ≤ s → Fq s = F s := by
  intro s hs
  rcases hs.lt_or_eq with hs | hs
  · have hcont : ContinuousOn (fun t => Fq t - F t) (Icc 0 s) :=
      (hc.mono Icc_subset_Ici_self).sub F_continuous.continuousOn
    have hder : ∀ t ∈ Ioo 0 s, HasDerivAt (fun t => Fq t - F t) 0 t := by
      intro t ht
      have h2 := (hd t ht.1).sub (F_hasDeriv_muB ht.1)
      rw [sub_self] at h2; exact h2
    obtain ⟨c, _, hc'⟩ := exists_hasDerivAt_eq_slope (fun t => Fq t - F t) (fun _ => (0 : ℝ)) hs hcont hder
    have hsne : s - 0 ≠ 0 := by linarith
    have : (Fq s - F s) - (Fq 0 - F 0) = 0 := by
      have := hc'.symm; rw [div_eq_zero_iff] at this; tauto
    rw [h0, F_zero] at this; linarith
  · subst hs; rw [h0, F_zero]

/-- T2 + T3: the AQUAL class plus the cap principle forces F_q = DRV1.F on [0, inf) -/
theorem T3_F_forced_by_cap {μq Fq : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0) (hcap : CapPrinciple μq a0)
    (hc : ContinuousOn Fq (Ici 0)) (h0 : Fq 0 = 0)
    (hd : ∀ s : ℝ, 0 < s → HasDerivAt Fq (μq (Real.sqrt s)) s) : ∀ s : ℝ, 0 ≤ s → Fq s = F s := by
  refine T3_F_forced hc h0 (fun s hs => ?_)
  rw [← T2_mu_forced ha hcap _ (Real.sqrt_pos.2 hs)]; exact hd s hs

/-! ## T4: kappa from the vacuum principle (re-proof of KFP1 T6) -/

/-- POSTULATE (vacuum principle; KFP1's `VacuumSourcedPerSteradian`, same definition): a length L > 0 at which the
    vacuum's field counted over one steradian, G rho L, equals c^2 / L, and a carries a body from rest to c over L. -/
def VacuumSourced (a G ρ c : ℝ) : Prop :=
  ∃ L : ℝ, (0 < L ∧ 1 * (G * ρ * L) = c ^ 2 / L) ∧ c ^ 2 = 2 * a * L

/-- T4: the vacuum principle gives a = (1/2) c sqrt(G rho). This is kappa = 1/2 FROM THE VACUUM POSTULATE. -/
theorem T4_kappa_half {a G ρ c : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (h : VacuumSourced a G ρ c) :
    a = 1 / 2 * c * Real.sqrt (G * ρ) := by
  obtain ⟨L, ⟨hL, hP⟩, hF⟩ := h
  set q := Real.sqrt (G * ρ) with hq
  have hq0 : 0 < q := Real.sqrt_pos.2 (by positivity)
  have hq2 : q ^ 2 = G * ρ := Real.sq_sqrt (by positivity)
  have h1 : (q * L) ^ 2 = c ^ 2 := by
    rw [one_mul, eq_div_iff hL.ne'] at hP; rw [mul_pow, hq2]; linarith
  have h2 : q * L = c := by
    have hqL : 0 < q * L := mul_pos hq0 hL
    have : (q * L - c) * (q * L + c) = 0 := by ring_nf; linarith
    rcases mul_eq_zero.1 this with h | h
    · linarith
    · linarith
  have h3 : c * (q * L) = 2 * a * L := by rw [h2]; linarith [hF]
  have : (c * q - 2 * a) * L = 0 := by linarith
  rcases mul_eq_zero.1 this with h | h
  · linarith
  · linarith

/-- T4 converse: a = (1/2) c sqrt(G rho) gives the vacuum principle (L = c / sqrt(G rho)). So the principle is
    EXACTLY as strong as kappa = 1/2: it is a restatement of the number, not a weaker premise (KFP1 T6, KME1). -/
theorem T4_converse {a G ρ c : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (h : a = 1 / 2 * c * Real.sqrt (G * ρ)) :
    VacuumSourced a G ρ c := by
  set q := Real.sqrt (G * ρ) with hq
  have hq0 : 0 < q := Real.sqrt_pos.2 (by positivity)
  have hq2 : q ^ 2 = G * ρ := Real.sq_sqrt (by positivity)
  refine ⟨c / q, ⟨by positivity, ?_⟩, ?_⟩
  · rw [one_mul, ← hq2]; field_simp
  · rw [h]; field_simp

/-- T4 as an iff, for any kappa: the vacuum principle holds at a0 = kappa c sqrt(G rho) iff kappa = 1/2 -/
theorem T4_iff {κ G ρ c : ℝ} (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    VacuumSourced (κ * c * Real.sqrt (G * ρ)) G ρ c ↔ κ = 1 / 2 := by
  have hq0 : 0 < Real.sqrt (G * ρ) := Real.sqrt_pos.2 (by positivity)
  constructor
  · intro h
    have := T4_kappa_half hc hG hρ h
    have h' : (κ - 1 / 2) * (c * Real.sqrt (G * ρ)) = 0 := by linarith
    rcases mul_eq_zero.1 h' with h | h
    · linarith
    · exact absurd h (by positivity)
  · intro hk; exact T4_converse hc hG hρ (by rw [hk])

/-! ## T5: the structure of first principles -/

/-- the footing's vacuum density, using DRV1's rho_crit (footings never pooled) -/
noncomputable def rhoFoot (G H0 ΩΛ : ℝ) : Footing → ℝ
  | .canonical => ΩΛ * rhoCrit G H0
  | .alt => rhoCrit G H0

theorem rhoFoot_pos {G H0 ΩΛ : ℝ} (hG : 0 < G) (hH : 0 < H0) (hΩ : 0 < ΩΛ) (f : Footing) :
    0 < rhoFoot G H0 ΩΛ f := by
  have := Real.pi_pos
  cases f <;> simp only [rhoFoot, rhoCrit] <;> positivity

/-- Everything except the vacuum principle and the measured value of X. -/
structure Core where
  /-- Newton's constant (measured data) -/
  G : ℝ
  /-- the speed of light (measured data) -/
  c : ℝ
  /-- the Hubble rate today (measured data) -/
  H0 : ℝ
  /-- the dark-energy fraction (measured data) -/
  ΩΛ : ℝ
  hG : 0 < G
  hc : 0 < c
  hH0 : 0 < H0
  hΩΛ : 0 < ΩΛ
  /-- the cold-dark-energy charge per unit baryon: an initial condition (its value is data, see `X_measured`) -/
  X : ℝ
  X_nonneg : 0 ≤ X
  /-- the screen length L*: a measured coupling of the action's stiffness term (P14) -/
  Lstar : ℝ
  Lstar_pos : 0 < Lstar
  /-- POSTULATE P7: which vacuum density sets the scale; one footing per instance, never pooled -/
  footing : Footing
  /-- the law's scale -/
  a0 : ℝ
  a0_pos : 0 < a0
  /-- POSTULATE (AQUAL class): the static response mu_q and Lagrangian F_q, F_q'(s) = mu_q(sqrt s) -/
  μq : ℝ → ℝ
  Fq : ℝ → ℝ
  Fq_cont : ContinuousOn Fq (Ici 0)
  Fq_zero : Fq 0 = 0
  Fq_deriv : ∀ s : ℝ, 0 < s → HasDerivAt Fq (μq (Real.sqrt s)) s
  /-- POSTULATE (cap principle): 1/g_d = 1/g + 1/a0 -/
  cap : CapPrinciple μq a0

/-- THE FIRST PRINCIPLES: the core, the measured X, and the vacuum principle on the chosen footing -/
structure FirstPrinciples extends Core where
  /-- measured initial condition (fitted to the CMB on the record; read as free, Carl's decision (2026-12-10)) -/
  X_measured : X = 541 / 100
  /-- POSTULATE (vacuum principle) on this footing's density -/
  vac : VacuumSourced a0 G (rhoFoot G H0 ΩΛ footing) c

namespace FirstPrinciples

variable (FP : FirstPrinciples)

/-- T5: the first principles give a DRV1.FormB with kappa := 1/2 -/
noncomputable def toFormB : FormB where
  G := FP.G
  c := FP.c
  hG := FP.hG
  hc := FP.hc
  H0 := FP.H0
  hH0 := FP.hH0
  ΩΛ := FP.ΩΛ
  hΩΛ := FP.hΩΛ
  κ := 1 / 2
  κ_fitted := rfl
  X := FP.X
  X_fitted := FP.X_measured
  Lstar := FP.Lstar
  Lstar_pos := FP.Lstar_pos

/-- T5: the scale a0 of the first principles IS DRV1's a0 with kappa = 1/2 on the same footing: kappa = 1/2 is a
    consequence of the vacuum postulate (and, by `T4_iff`, equivalent to it) -/
theorem a0_eq : FP.a0 = (toFormB FP).a0 FP.footing := by
  have h := T4_kappa_half FP.hc FP.hG (rhoFoot_pos FP.hG FP.hH0 FP.hΩΛ FP.footing) FP.vac
  rcases hf : FP.footing with _ | _ <;>
    · rw [hf] at h
      simp only [FormB.a0, a0tie, toFormB, rhoFoot] at h ⊢
      exact h

/-- T3 for the theory: the Lagrangian is forced to DRV1.F -/
theorem F_forced : ∀ s : ℝ, 0 ≤ s → FP.Fq s = F s :=
  T3_F_forced_by_cap FP.a0_pos FP.cap FP.Fq_cont FP.Fq_zero FP.Fq_deriv

/-- T2 for the theory: the response is forced to DRV1.muB -/
theorem mu_forced : ∀ x : ℝ, 0 < x → FP.μq x = muB x := T2_mu_forced FP.a0_pos FP.cap

/-- the screen P14 with the measured L* -/
def screen : P14Screen := ⟨FP.Lstar, FP.Lstar_pos⟩

end FirstPrinciples

/-! ## A static spherical system with an arbitrary AQUAL response (the cap principle then fixes it) -/

/-- DRV1's `StaticSphere` with the response left as mu_q (P2-P4 unchanged) -/
structure CapSphere (G a0 : ℝ) (μq : ℝ → ℝ) where
  g : ℝ → ℝ
  gN : ℝ → ℝ
  M : ℝ → ℝ
  ρ : ℝ → ℝ
  EL : ∀ r, 0 < r →
    HasDerivAt (fun s => s ^ 2 * (μq (g s / a0) * g s)) (G * (4 * π * r ^ 2 * ρ r)) r
  newton : ∀ r, r ≠ 0 → gN r = G * M r / r ^ 2
  mass : ∀ r, 0 < r → HasDerivAt M (4 * π * r ^ 2 * ρ r) r
  reg : Tendsto (fun r => r ^ 2 * (μq (g r / a0) * g r - gN r)) (𝓝[>] 0) (𝓝 0)
  g_pos : ∀ r, 0 < r → 0 < g r
  M_pos : ∀ r, 0 < r → 0 < M r
  ρ_nonneg : ∀ r, 0 < r → 0 ≤ ρ r

/-- once mu_q = muB on (0, inf) (T2), a CapSphere is a DRV1.StaticSphere -/
noncomputable def CapSphere.toStatic {G a0 : ℝ} {μq : ℝ → ℝ} (S : CapSphere G a0 μq) (ha : 0 < a0)
    (hμ : ∀ x : ℝ, 0 < x → μq x = muB x) : StaticSphere G a0 where
  g := S.g
  gN := S.gN
  M := S.M
  ρ := S.ρ
  EL := by
    intro r hr
    refine (S.EL r hr).congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds hr] with s hs
    rw [hμ _ (div_pos (S.g_pos s hs) ha)]
  newton := S.newton
  mass := S.mass
  reg := by
    refine S.reg.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    rw [hμ _ (div_pos (S.g_pos s hs) ha)]
  g_pos := S.g_pos
  M_pos := S.M_pos
  ρ_nonneg := S.ρ_nonneg

/-- every DRV1.StaticSphere is a CapSphere with mu_q = muB (so CapSpheres exist: `StaticSphere.pointMass`) -/
def ofStatic {G a0 : ℝ} (S : StaticSphere G a0) : CapSphere G a0 muB :=
  ⟨S.g, S.gN, S.M, S.ρ, S.EL, S.newton, S.mass, S.reg, S.g_pos, S.M_pos, S.ρ_nonneg⟩

/-! ## T6: the chain -/

/-- a0's closed value on the chosen footing (never pooled) -/
def ClosedValue (f : Footing) (a0 c H0 ΩΛ : ℝ) : Prop :=
  match f with
  | .alt => a0 = c * H0 / Zfoot
  | .canonical => a0 = Real.sqrt ΩΛ * (c * H0 / Zfoot)

/-- T6: THE CHAIN. From the first principles, one static spherical system with an AQUAL response (CapSphere) and the
    FRW background, DRV1's headline theorems follow with no fitted kappa and no chosen F or mu:
    (0) mu and F are forced; (1) law, nu form; (2) law, rule-4 form; (3) Newtonian limit; (4) deep form;
    (5) BTFR limit; (6) phantom mass derivative and non-negativity; (7) a0's closed value on the footing, with
    5.7888 < Zfoot < 5.7889; (8) dust dilution of the conserved charge; (9) the expansion with Omega_m share
    (1 + X) Omega_b; (10) the screen: Newton inside L*, the law outside. -/
theorem T6_chain (FP : FirstPrinciples) (S : CapSphere FP.G FP.a0 FP.μq)
    (B : Background FP.G FP.H0 FP.X) :
    -- (0)
    (∀ x : ℝ, 0 < x → FP.μq x = muB x) ∧ (∀ s : ℝ, 0 ≤ s → FP.Fq s = F s) ∧
    -- (1)
    (∀ r, 0 < r → S.g r = nuB (S.gN r / FP.a0) * S.gN r) ∧
    -- (2)
    (∀ r, 0 < r → S.g r ^ 2 / (FP.a0 + S.g r) = S.gN r) ∧
    -- (3)
    (∀ r, 0 < r → 0 ≤ S.g r - S.gN r ∧ S.g r - S.gN r ≤ FP.a0) ∧
    -- (4)
    (∀ r, 0 < r → S.g r = (nuB (S.gN r / FP.a0) * Real.sqrt (S.gN r / FP.a0)) * Real.sqrt (S.gN r * FP.a0)) ∧
    -- (5)
    (∀ M : ℝ, 0 < M → Tendsto (fun r : ℝ => ((FP.G * M / r) * nuB (FP.G * M / (r ^ 2 * FP.a0))) ^ 2) atTop
      (𝓝 (FP.G * M * FP.a0))) ∧
    -- (6)
    (∀ r, 0 < r →
      HasDerivAt (fun s => (nuB (FP.G * S.M s / (s ^ 2 * FP.a0)) - 1) * S.M s)
        (4 * π * r ^ 2 * rhoPh FP.G FP.a0 r (S.ρ r) (FP.G * S.M r / (r ^ 2 * FP.a0))) r ∧
      0 ≤ rhoPh FP.G FP.a0 r (S.ρ r) (FP.G * S.M r / (r ^ 2 * FP.a0))) ∧
    -- (7)
    ClosedValue FP.footing FP.a0 FP.c FP.H0 FP.ΩΛ ∧ (5.7888 < Zfoot ∧ Zfoot < 5.7889) ∧
    -- (8)
    (∀ t, B.n t = B.n 0 / B.a t ^ 3) ∧
    -- (9)
    (∀ t, B.H t ^ 2 / FP.H0 ^ 2 =
      (1 + FP.X) * (B.n 0 / rhoCrit FP.G FP.H0) / B.a t ^ 3 + B.ρL / rhoCrit FP.G FP.H0) ∧
    -- (10)
    (∀ r gN : ℝ, r < FP.Lstar → FP.screen.field FP.a0 r gN = gN) ∧
    (∀ r gN : ℝ, FP.Lstar ≤ r → FP.screen.field FP.a0 r gN = nuB (gN / FP.a0) * gN) := by
  have ha := FP.a0_pos
  have hG := FP.hG
  set T := S.toStatic ha FP.mu_forced with hT
  refine ⟨FP.mu_forced, FP.F_forced, T.law hG ha, T.law_rule4 ha, fun r hr => T.newton_limit hG ha hr,
    fun r hr => T.deep hG ha hr, fun M hM => ?_, fun r hr => T.phantom hG ha hr, ?_, Z_bounds, B.dust,
    B.expansion hG FP.hH0, fun r gN h => FP.screen.newton_inside h, fun r gN h => FP.screen.law_outside h⟩
  · have := (FP.toFormB).btfr_limit FP.footing hM
    rw [← FP.a0_eq] at this; exact this
  · have h := FP.a0_eq
    rcases hf : FP.footing with _ | _
    · simp only [ClosedValue]; rw [h, hf]; exact (FP.toFormB).a0_canonical_value
    · simp only [ClosedValue]; rw [h, hf]; exact (FP.toFormB).a0_alt_value.1

/-- the chain's premises are satisfiable: a FirstPrinciples on each footing (placeholder numbers, not data), with a
    CapSphere (DRV1's point mass) and a Background (de Sitter) -/
theorem T6_consistent (f : Footing) :
    ∃ FP : FirstPrinciples, FP.footing = f ∧ Nonempty (CapSphere FP.G FP.a0 FP.μq) ∧
      Nonempty (Background FP.G FP.H0 FP.X) := by
  have hρ := rhoFoot_pos (G := 1) (H0 := 1) (ΩΛ := 7 / 10) one_pos one_pos (by norm_num) f
  have ha : 0 < 1 / 2 * (1 : ℝ) * Real.sqrt (1 * rhoFoot 1 1 (7 / 10) f) := by
    have := Real.sqrt_pos.2 (by positivity : (0 : ℝ) < 1 * rhoFoot 1 1 (7 / 10) f); positivity
  let FP : FirstPrinciples :=
    { G := 1, c := 1, H0 := 1, ΩΛ := 7 / 10, hG := one_pos, hc := one_pos, hH0 := one_pos,
      hΩΛ := by norm_num, X := 541 / 100, X_nonneg := by norm_num, Lstar := 1, Lstar_pos := one_pos,
      footing := f, a0 := 1 / 2 * 1 * Real.sqrt (1 * rhoFoot 1 1 (7 / 10) f), a0_pos := ha,
      μq := muB, Fq := F, Fq_cont := F_continuous.continuousOn, Fq_zero := F_zero,
      Fq_deriv := fun _ hs => F_hasDeriv_muB hs, cap := muB_cap ha, X_measured := rfl,
      vac := T4_converse one_pos one_pos hρ rfl }
  exact ⟨FP, rfl, ⟨ofStatic (StaticSphere.pointMass one_pos ha 1 one_pos)⟩,
    Background.exists_bg one_pos one_pos⟩

/-! ## T7: independence (nothing else in the chain fixes kappa, X or L*) -/

/-- T7(a): for EVERY kappa' > 0 there is a model of the core (all principles except the vacuum principle, with
    X = 5.41 as measured) with a0 = kappa' c sqrt(G rho) on either footing, and with a CapSphere and a Background.
    The vacuum principle holds in it iff kappa' = 1/2. -/
theorem T7a_kappa_free (κ' : ℝ) (hκ : 0 < κ') (f : Footing) :
    ∃ C : Core, C.footing = f ∧ C.X = 541 / 100 ∧
      C.a0 = κ' * C.c * Real.sqrt (C.G * rhoFoot C.G C.H0 C.ΩΛ C.footing) ∧
      Nonempty (CapSphere C.G C.a0 C.μq) ∧ Nonempty (Background C.G C.H0 C.X) ∧
      (VacuumSourced C.a0 C.G (rhoFoot C.G C.H0 C.ΩΛ C.footing) C.c ↔ κ' = 1 / 2) := by
  have hρ := rhoFoot_pos (G := 1) (H0 := 1) (ΩΛ := 7 / 10) one_pos one_pos (by norm_num) f
  have ha : 0 < κ' * (1 : ℝ) * Real.sqrt (1 * rhoFoot 1 1 (7 / 10) f) := by
    have := Real.sqrt_pos.2 (by positivity : (0 : ℝ) < 1 * rhoFoot 1 1 (7 / 10) f); positivity
  let C : Core :=
    { G := 1, c := 1, H0 := 1, ΩΛ := 7 / 10, hG := one_pos, hc := one_pos, hH0 := one_pos,
      hΩΛ := by norm_num, X := 541 / 100, X_nonneg := by norm_num, Lstar := 1, Lstar_pos := one_pos,
      footing := f, a0 := κ' * 1 * Real.sqrt (1 * rhoFoot 1 1 (7 / 10) f), a0_pos := ha,
      μq := muB, Fq := F, Fq_cont := F_continuous.continuousOn, Fq_zero := F_zero,
      Fq_deriv := fun _ hs => F_hasDeriv_muB hs, cap := muB_cap ha }
  exact ⟨C, rfl, rfl, rfl, ⟨ofStatic (StaticSphere.pointMass one_pos ha 1 one_pos)⟩,
    Background.exists_bg one_pos one_pos, T4_iff one_pos one_pos hρ⟩

/-- T7(b): with `X_measured` dropped, the principles (core + vacuum principle) are satisfiable with ANY X' >= 0 and
    ANY L' > 0, with a CapSphere and a Background: X and L* are data, not consequences of the chain. -/
theorem T7b_X_Lstar_free (X' L' : ℝ) (hX : 0 ≤ X') (hL : 0 < L') (f : Footing) :
    ∃ C : Core, C.footing = f ∧ C.X = X' ∧ C.Lstar = L' ∧
      VacuumSourced C.a0 C.G (rhoFoot C.G C.H0 C.ΩΛ C.footing) C.c ∧
      Nonempty (CapSphere C.G C.a0 C.μq) ∧ Nonempty (Background C.G C.H0 C.X) := by
  have hρ := rhoFoot_pos (G := 1) (H0 := 1) (ΩΛ := 7 / 10) one_pos one_pos (by norm_num) f
  have ha : 0 < 1 / 2 * (1 : ℝ) * Real.sqrt (1 * rhoFoot 1 1 (7 / 10) f) := by
    have := Real.sqrt_pos.2 (by positivity : (0 : ℝ) < 1 * rhoFoot 1 1 (7 / 10) f); positivity
  let C : Core :=
    { G := 1, c := 1, H0 := 1, ΩΛ := 7 / 10, hG := one_pos, hc := one_pos, hH0 := one_pos,
      hΩΛ := by norm_num, X := X', X_nonneg := hX, Lstar := L', Lstar_pos := hL,
      footing := f, a0 := 1 / 2 * 1 * Real.sqrt (1 * rhoFoot 1 1 (7 / 10) f), a0_pos := ha,
      μq := muB, Fq := F, Fq_cont := F_continuous.continuousOn, Fq_zero := F_zero,
      Fq_deriv := fun _ hs => F_hasDeriv_muB hs, cap := muB_cap ha }
  exact ⟨C, rfl, rfl, rfl, T4_converse one_pos one_pos hρ rfl,
    ⟨ofStatic (StaticSphere.pointMass one_pos ha 1 one_pos)⟩, Background.exists_bg one_pos one_pos⟩

end FPC1

#print axioms FPC1.T1_cap_iff_law
#print axioms FPC1.T1_cap_below
#print axioms FPC1.T1_cap_product
#print axioms FPC1.T1_cap_nu
#print axioms FPC1.T2_mu_forced
#print axioms FPC1.muB_cap
#print axioms FPC1.F_zero
#print axioms FPC1.F_continuous
#print axioms FPC1.F_hasDeriv_muB
#print axioms FPC1.T3_F_forced
#print axioms FPC1.T3_F_forced_by_cap
#print axioms FPC1.T4_kappa_half
#print axioms FPC1.T4_converse
#print axioms FPC1.T4_iff
#print axioms FPC1.rhoFoot_pos
#print axioms FPC1.FirstPrinciples.toFormB
#print axioms FPC1.FirstPrinciples.a0_eq
#print axioms FPC1.FirstPrinciples.F_forced
#print axioms FPC1.FirstPrinciples.mu_forced
#print axioms FPC1.CapSphere.toStatic
#print axioms FPC1.ofStatic
#print axioms FPC1.T6_chain
#print axioms FPC1.T6_consistent
#print axioms FPC1.T7a_kappa_free
#print axioms FPC1.T7b_X_Lstar_free
