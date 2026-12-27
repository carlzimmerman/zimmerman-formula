import Mathlib

/-! SPS4: can calm cold dark energy ignore a host's stirred halo, and at what price?
Every statement is a mathematical consequence of the hypotheses written in it. Nothing here says
that nature works this way, or that the action of SPS4 is right.

Pulls between species come from an inner product (the inverse field metric of a static action with
linear couplings): ordinary matter has charge b, stirred cold dark energy s, calm cold dark energy c.
A positive (healthy) field metric is an inner product space. -/

open scoped RealInnerProductSpace

noncomputable section

namespace SPS4

/-- the law's extra pull at Newtonian pull y (simple mu): h(y) = (nu(y) - 1) y -/
def hx (a0 y : ℝ) : ℝ := (Real.sqrt (y ^ 2 + 4 * a0 * y) - y) / 2

/-- the law: pull on ordinary matter at Newtonian pull y -/
def law (a0 y : ℝ) : ℝ := y + hx a0 y

/-- quadratic form of the pulls [[1,1,1],[1,1+ε,0],[1,0,γ]] (ordinary, stirred, calm) -/
def qf (ε γ x1 x2 x3 : ℝ) : ℝ :=
  x1 ^ 2 + (1 + ε) * x2 ^ 2 + γ * x3 ^ 2 + 2 * x1 * x2 + 2 * x1 * x3

/-- the potential the calm fluid answers: pulls G_cb, G_cs, G_cc times the Newtonian potentials
of ordinary, stirred and calm matter -/
def calmPot {X : Type} (Gcb Gcs Gcc : ℝ) (Nb Ns Nk : X → ℝ) : X → ℝ :=
  fun x => Gcb * Nb x + Gcs * Ns x + Gcc * Nk x

/-! ## Statements -/

/-- G, the price: for any healthy field metric, (G_bc - G_sc)^2 ≤ (G_bb - 2 G_bs + G_ss) G_cc -/
def StmtPrice : Prop :=
  ∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (b s c : E),
    (⟪b, c⟫ - ⟪s, c⟫) ^ 2 ≤ (⟪b, b⟫ - 2 * ⟪b, s⟫ + ⟪s, s⟫) * ⟪c, c⟫

/-- if ordinary and stirred matter pull alike and calm ignores stirred, calm ignores ordinary matter too -/
def StmtNoLaw : Prop :=
  ∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (b s c : E),
    ⟪b, b⟫ = ⟪b, s⟫ → ⟪s, s⟫ = ⟪b, s⟫ → ⟪s, c⟫ = 0 → ⟪b, c⟫ = 0

/-- reciprocity: if calm ignores stirred, stirred ignores calm -/
def StmtRecip : Prop :=
  ∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (s c : E), ⟪s, c⟫ = 0 → ⟪c, s⟫ = 0

/-- health of the pulls matrix: positive exactly when ε > 0 and γ ≥ 1 + 1/ε -/
def StmtHealth : Prop :=
  ∀ ε γ : ℝ, (∀ x1 x2 x3 : ℝ, 0 ≤ qf ε γ x1 x2 x3) ↔ (0 < ε ∧ 1 + 1 / ε ≤ γ)

/-- the charges of candidate a3: b = (1,0), s = (1, √ε), c = (1, -1/√ε) -/
def StmtCharges : Prop :=
  ∀ ε : ℝ, 0 < ε →
    1 * 1 + Real.sqrt ε * (-(1 / Real.sqrt ε)) = 0 ∧
    1 * 1 + Real.sqrt ε * Real.sqrt ε = 1 + ε ∧
    1 * 1 + (-(1 / Real.sqrt ε)) * (-(1 / Real.sqrt ε)) = 1 + 1 / ε

/-- zero response: with G_cs = 0 the calm potential does not depend on the stirred matter, and its
response to a purely stirred source is zero -/
def StmtZero : Prop :=
  ∀ {X : Type} (Gcb Gcc : ℝ) (Nb Ns Ns' Nk : X → ℝ),
    calmPot Gcb 0 Gcc Nb Ns Nk = calmPot Gcb 0 Gcc Nb Ns' Nk ∧
    calmPot Gcb 0 Gcc (fun _ => 0) Ns (fun _ => 0) = fun _ => 0

/-- lone galaxy: h is between 0 and a0, inverts q ↦ q^2/(a0 - q), and y + h obeys mu(g/a0) g = y -/
def StmtLone : Prop :=
  ∀ a0 y : ℝ, 0 < a0 → 0 < y →
    0 < hx a0 y ∧ hx a0 y < a0 ∧ (hx a0 y) ^ 2 / (a0 - hx a0 y) = y ∧
    (law a0 y) ^ 2 = y * (law a0 y + a0)

/-- the calm equation has one solution only -/
def StmtUnique : Prop :=
  ∀ a0 y g : ℝ, 0 < a0 → 0 < y → 0 ≤ g → g < a0 → (g ^ 2 / (a0 - g) = y ↔ g = hx a0 y)

/-- host outskirts (a3): the calm equation g^2/(a0-g) + γ g = y_b + G_cs y_s + γ g with G_cs = 0 has
the lone galaxy's solution whatever the stirred pull y_s, and the pull on ordinary matter is the law
of ordinary matter plus Newton's pull of the stirred halo: no double counting -/
def StmtOutskirts : Prop :=
  ∀ a0 γ yb ys g : ℝ, 0 < a0 → 0 < yb → 0 ≤ g → g < a0 →
    (g ^ 2 / (a0 - g) + γ * g = yb + 0 * ys + γ * g ↔ g = hx a0 yb) ∧
    (yb + ys + hx a0 yb) - law a0 yb = ys

/-- halo core: with S = 0 there is no calm mass and the pull is Newton's -/
def StmtCore : Prop :=
  ∀ P yb ys : ℝ, (0 : ℝ) * P = 0 ∧ yb + ys + 1 * ((0 : ℝ) * P) = yb + ys

/-- large radius: the law of ordinary matter is at least sqrt(a0 y), so the stirred Newtonian part
y_s over it is at most y_s / sqrt(a0 y_b), which falls as 1/r -/
def StmtLarge : Prop :=
  ∀ a0 y : ℝ, 0 < a0 → 0 < y → Real.sqrt (a0 * y) ≤ law a0 y

/-- b: no response that sees only the total mass can give the law of ordinary matter plus Newton of
the stirred halo for every split (u = G M_b/r^2, v = G M_s/r^2) -/
def StmtNoScreen : Prop :=
  ∀ a0 y : ℝ, 0 < a0 → 0 < y →
    ∀ F : ℝ → ℝ, ¬ (∀ u v : ℝ, 0 < u → 0 ≤ v → F (u + v) = law a0 u + v)

/-- health of calm ripples in a3: omega_L^2 / rho_c = W_Q'' + 4 pi G gamma (1 - S) > 0 -/
def StmtOsc : Prop :=
  ∀ Wpp γ S G : ℝ, 0 < Wpp → 0 ≤ γ → S ≤ 1 → 0 ≤ G → 0 < Wpp + 4 * Real.pi * G * γ * (1 - S)

/-- c without an action: calm ignores stirred but stirred feels calm; the net force is not zero -/
def StmtMomentum : Prop :=
  ∀ G mk ms d : ℝ, 0 < G → 0 < mk → 0 < ms → 0 < d → (0 : ℝ) + (-(G * ms * mk / d ^ 2)) ≠ 0

/-! ## Facts about h -/

lemma hx_facts {a0 y : ℝ} (ha : 0 < a0) (hy : 0 < y) :
    0 < hx a0 y ∧ (hx a0 y) ^ 2 = y * (a0 - hx a0 y) ∧ hx a0 y < a0 := by
  set R := Real.sqrt (y ^ 2 + 4 * a0 * y) with hRdef
  have hR2 : R ^ 2 = y ^ 2 + 4 * a0 * y := Real.sq_sqrt (by positivity)
  have hR0 : 0 ≤ R := Real.sqrt_nonneg _
  have hRy : y < R := by nlinarith
  have hpos : 0 < hx a0 y := by unfold hx; rw [← hRdef]; linarith
  have hrel : (hx a0 y) ^ 2 = y * (a0 - hx a0 y) := by
    unfold hx; rw [← hRdef]; linear_combination (1 / 4 : ℝ) * hR2
  refine ⟨hpos, hrel, ?_⟩
  nlinarith

/-! ## Proofs -/

theorem price : StmtPrice := by
  intro E _ _ b s c
  have h := real_inner_mul_inner_self_le (b - s) c
  simp only [inner_sub_left, inner_sub_right] at h
  rw [real_inner_comm b s] at h
  nlinarith [h]

theorem noLaw : StmtNoLaw := by
  intro E _ _ b s c h1 h2 h3
  have h := price b s c
  rw [h1, h2, h3] at h
  have : ⟪b, c⟫ ^ 2 ≤ 0 := by nlinarith [h]
  exact pow_eq_zero_iff (n := 2) (by norm_num) |>.mp (le_antisymm this (sq_nonneg _))

theorem recip : StmtRecip := by
  intro E _ _ s c h
  rw [real_inner_comm]; exact h

theorem health : StmtHealth := by
  intro ε γ
  constructor
  · intro H
    have he : 0 ≤ ε := by have := H (-1) 1 0; unfold qf at this; nlinarith
    have hne : ε ≠ 0 := by
      intro h0
      have := H (-1 - (|γ| + 1)) (|γ| + 1) 1
      unfold qf at this; rw [h0] at this
      have hk : (-1 - (|γ| + 1)) ^ 2 + (1 + 0) * (|γ| + 1) ^ 2 + γ * 1 ^ 2
          + 2 * (-1 - (|γ| + 1)) * (|γ| + 1) + 2 * (-1 - (|γ| + 1)) * 1 = γ - 1 - 2 * (|γ| + 1) := by ring
      rw [hk] at this
      linarith [le_abs_self γ, abs_nonneg γ]
    have hp : 0 < ε := lt_of_le_of_ne he (Ne.symm hne)
    refine ⟨hp, ?_⟩
    have key : qf ε γ (-1 - 1 / ε) (1 / ε) 1 = γ - 1 - 1 / ε := by
      unfold qf; field_simp; ring
    have := H (-1 - 1 / ε) (1 / ε) 1
    rw [key] at this; linarith
  · rintro ⟨hp, hg⟩ x1 x2 x3
    have key : qf ε γ x1 x2 x3 =
        (x1 + x2 + x3) ^ 2 + ε * (x2 - x3 / ε) ^ 2 + (γ - 1 - 1 / ε) * x3 ^ 2 := by
      unfold qf; field_simp; ring
    rw [key]
    have h1 : 0 ≤ γ - 1 - 1 / ε := by linarith
    positivity

theorem charges : StmtCharges := by
  intro ε hε
  have hs : 0 < Real.sqrt ε := Real.sqrt_pos.mpr hε
  have hss : Real.sqrt ε * Real.sqrt ε = ε := Real.mul_self_sqrt hε.le
  refine ⟨?_, ?_, ?_⟩
  · field_simp; ring
  · rw [hss]; ring
  · have : (-(1 / Real.sqrt ε)) * (-(1 / Real.sqrt ε)) = 1 / ε := by
      rw [neg_mul_neg, div_mul_div_comm, one_mul, hss]
    rw [this]; ring

theorem zero : StmtZero := by
  intro X Gcb Gcc Nb Ns Ns' Nk
  constructor
  · funext x; simp [calmPot]
  · funext x; simp [calmPot]

theorem lone : StmtLone := by
  intro a0 y ha hy
  obtain ⟨hpos, hrel, hlt⟩ := hx_facts ha hy
  refine ⟨hpos, hlt, ?_, ?_⟩
  · rw [div_eq_iff (by linarith)]; linarith
  · unfold law; linear_combination hrel

theorem unique : StmtUnique := by
  intro a0 y g ha hy hg hga
  obtain ⟨hpos, hrel, hlt⟩ := hx_facts ha hy
  constructor
  · intro h
    rw [div_eq_iff (by linarith)] at h
    have hfac : (g - hx a0 y) * (g + hx a0 y + y) = 0 := by linear_combination h - hrel
    rcases mul_eq_zero.mp hfac with h1 | h1
    · linarith
    · nlinarith
  · intro h; subst h; rw [div_eq_iff (by linarith)]; linarith

theorem outskirts : StmtOutskirts := by
  intro a0 γ yb ys g ha hyb hg hga
  refine ⟨?_, ?_⟩
  · have e : (g ^ 2 / (a0 - g) + γ * g = yb + 0 * ys + γ * g) ↔ g ^ 2 / (a0 - g) = yb := by
      constructor <;> intro h <;> linarith
    rw [e]; exact unique a0 yb g ha hyb hg hga
  · unfold law; ring

theorem core : StmtCore := by
  intro P yb ys; constructor <;> ring

theorem large : StmtLarge := by
  intro a0 y ha hy
  set R := Real.sqrt (y ^ 2 + 4 * a0 * y) with hRdef
  have hR2 : R ^ 2 = y ^ 2 + 4 * a0 * y := Real.sq_sqrt (by positivity)
  have hR0 : 0 ≤ R := Real.sqrt_nonneg _
  set s := Real.sqrt (a0 * y) with hsdef
  have hs2 : s ^ 2 = a0 * y := Real.sq_sqrt (by positivity)
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hl : law a0 y = (y + R) / 2 := by unfold law hx; rw [← hRdef]; ring
  rw [hl]
  nlinarith [sq_nonneg (y + R - 2 * s), sq_nonneg (R - 2 * s), mul_nonneg hR0 hy.le]

theorem noScreen : StmtNoScreen := by
  intro a0 y ha hy F hF
  have e1 := hF (2 * y) 0 (by linarith) le_rfl
  have e2 := hF y y hy hy.le
  rw [add_zero] at e1
  rw [show y + y = 2 * y by ring] at e2
  have heq : hx a0 (2 * y) = hx a0 y := by
    unfold law at e1 e2; linarith
  obtain ⟨_, r1, l1⟩ := hx_facts ha hy
  obtain ⟨_, r2, _⟩ := hx_facts ha (by linarith : 0 < 2 * y)
  rw [heq] at r2
  nlinarith

theorem osc : StmtOsc := by
  intro Wpp γ S G hW hγ hS hG
  have : 0 ≤ 4 * Real.pi * G * γ * (1 - S) := by
    have := Real.pi_pos
    have h1 : 0 ≤ 1 - S := by linarith
    positivity
  linarith

theorem momentum : StmtMomentum := by
  intro G mk ms d hG hk hs hd
  have : 0 < G * ms * mk / d ^ 2 := by positivity
  linarith

theorem all : StmtPrice ∧ StmtNoLaw ∧ StmtRecip ∧ StmtHealth ∧ StmtCharges ∧ StmtZero ∧ StmtLone ∧
    StmtUnique ∧ StmtOutskirts ∧ StmtCore ∧ StmtLarge ∧ StmtNoScreen ∧ StmtOsc ∧ StmtMomentum :=
  ⟨price, noLaw, recip, health, charges, zero, lone, unique, outskirts, core, large, noScreen, osc, momentum⟩

/-! ## Altered statements, each proved false here (and refused in the SPS4_MUTATE files) -/

/-- M1: health with γ ≥ 1/ε in place of 1 + 1/ε -/
def StmtM1 : Prop := ∀ ε γ : ℝ, (∀ x1 x2 x3 : ℝ, 0 ≤ qf ε γ x1 x2 x3) ↔ (0 < ε ∧ 1 / ε ≤ γ)
/-- M2: calm ignores stirred with G_cs = 1 (SPS1's coupling) -/
def StmtM2 : Prop := ∀ {X : Type} (Gcb Gcc : ℝ) (Nb Ns Ns' Nk : X → ℝ),
    calmPot Gcb 1 Gcc Nb Ns Nk = calmPot Gcb 1 Gcc Nb Ns' Nk
/-- M3: with eps = 0 (ordinary and stirred pull alike) a strong calm self-pull is healthy -/
def StmtM3 : Prop := ∀ x1 x2 x3 : ℝ, 0 ≤ qf 0 100 x1 x2 x3
/-- M4: the a3 charges with the wrong sign of the calm charge still cancel -/
def StmtM4 : Prop := ∀ ε : ℝ, 0 < ε → 1 * 1 + Real.sqrt ε * (1 / Real.sqrt ε) = 0
/-- M5: no screening, with a constant extra pull in place of h -/
def StmtM5 : Prop := ∀ K : ℝ, ∀ F : ℝ → ℝ, ¬ (∀ u v : ℝ, 0 < u → 0 ≤ v → F (u + v) = u + K + v)
/-- M6: reciprocity broken: calm ignores stirred but stirred feels calm, and momentum is kept -/
def StmtM6 : Prop := ∀ G mk ms d : ℝ, 0 < G → 0 < mk → 0 < ms → 0 < d → (0 : ℝ) + (-(G * ms * mk / d ^ 2)) = 0

theorem M1_false : ¬ StmtM1 := by
  intro h
  have hr := (h 1 1).mpr ⟨by norm_num, by norm_num⟩ (-2) 1 1
  unfold qf at hr; norm_num at hr

theorem M2_false : ¬ StmtM2 := by
  intro h
  have := congrFun (h (X := Unit) 0 0 (fun _ => 0) (fun _ => 0) (fun _ => 1) (fun _ => 0)) ()
  simp [calmPot] at this

theorem M3_false : ¬ StmtM3 := by
  intro h
  have := h (-1 - 101) 101 1
  unfold qf at this; norm_num at this

theorem M4_false : ¬ StmtM4 := by
  intro h
  have := h 1 one_pos
  simp at this

theorem M5_false : ¬ StmtM5 := by
  intro h
  exact h 0 (fun t => t) (fun u v _ _ => by ring)

theorem M6_false : ¬ StmtM6 := by
  intro h
  have := h 1 1 1 1 one_pos one_pos one_pos one_pos
  norm_num at this

end SPS4

#print axioms SPS4.price
#print axioms SPS4.noLaw
#print axioms SPS4.recip
#print axioms SPS4.health
#print axioms SPS4.charges
#print axioms SPS4.zero
#print axioms SPS4.lone
#print axioms SPS4.unique
#print axioms SPS4.outskirts
#print axioms SPS4.core
#print axioms SPS4.large
#print axioms SPS4.noScreen
#print axioms SPS4.osc
#print axioms SPS4.momentum
#print axioms SPS4.all
#print axioms SPS4.M1_false
#print axioms SPS4.M2_false
#print axioms SPS4.M3_false
#print axioms SPS4.M4_false
#print axioms SPS4.M5_false
#print axioms SPS4.M6_false
