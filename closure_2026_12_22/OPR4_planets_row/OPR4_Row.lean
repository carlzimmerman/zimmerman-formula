import OPR4_Witness

/-!
# OPR4_Row: the action joined to the static equations (added after the criteria: corollaries only)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace OPR4
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

variable {U : Set X} {n z r0 : X → ℝ} {W F e : ℝ → ℝ} {dF0 : ℝ}

/-- Held clock, static field, fluid at rest, P held at zero: (A) is stationary iff E00 = 0 and Eij = 0 on U. -/
theorem action_static_held (hs : StaticOK U n z) (mu gam K : ℝ) (hK : K ≠ 0) (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hf : FluidOK U (stG n z) e r0 vrest) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc → (∀ c, δ.P c = 0) →
        HasDerivAt (dSA 0 mu gam K W F e (stG n z) tauH lam0 r0 vrest δ) 0 0) ↔
      ∀ x ∈ U, E00 K mu n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) x = 0 ∧
        ∀ i j, Eij K mu n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) i j x = 0 := by
  obtain ⟨hm, hc⟩ := held_clock hs mu K
  rw [field_equations_screened 0 mu gam K hK hWc hFc hW hW0 hF hF0 hm hf]
  refine forall₂_congr fun x hx => ?_
  rw [static_held_iff hs mu gam K hK hW0 hF0 hf hx]
  exact and_iff_left (hc x hx).2

/-- Free-falling clock (Q = 1) on a static field, fluid at rest, every field varied: the same with mu = 0. -/
theorem action_static_fall (hs : StaticOK U n z) (mu gam K : ℝ) (hK : K ≠ 0) (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) {tau : X → ℝ}
    (hbg : MBg U (stG n z) tau lam0) (hQ : ∀ x ∈ U, FEQ1.Qc (stG n z) tau x = 1)
    (hf : FluidOK U (stG n z) e r0 vrest) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc →
        HasDerivAt (dSA 0 mu gam K W F e (stG n z) tau lam0 r0 vrest δ) 0 0) ↔
      ∀ x ∈ U, E00 K 0 n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) x = 0 ∧
        ∀ i j, Eij K 0 n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) i j x = 0 := by
  rw [screened_is_einstein 0 mu gam K hK hWc hFc hW hW0 hF hF0 hbg hf hQ]
  exact forall₂_congr fun x hx => static_fall_iff hs K hf hx

/-! ## reading off the PPN coefficients -/

/-- a ball of constant density 1: V = c - (2 pi/3)|x|^2 and the potentials of r V, r Pi = a, q = b. -/
def Vb (c : ℝ) : X → ℝ := fun x => -(2 * Real.pi / 3) * rad2 x + c * 1
def P2b (c : ℝ) : X → ℝ := fun x => -(2 * Real.pi / 3 * c) * rad2 x + 2 * Real.pi ^ 2 / 15 * 1 * rad2 x ^ 2
def Pcb (a : ℝ) : X → ℝ := fun x => -(2 * Real.pi / 3 * a) * rad2 x + 0 * 1

lemma ball_data (c a : ℝ) : (Pot Set.univ (Vb c) ∧ Pot Set.univ (P2b c) ∧ Pot Set.univ (Pcb a)) ∧ ∀ x,
    lap (Vb c) x = -(4 * Real.pi * 1) ∧ lap (P2b c) x = -(4 * Real.pi * (1 * Vb c x)) ∧
      lap (Pcb a) x = -(4 * Real.pi * a) ∧ dot (Vb c) (Vb c) x = 16 * Real.pi ^ 2 / 9 * rad2 x := by
  have c1 : Pot Set.univ rad2 := rad2_cd.contDiffOn
  have c2 : Pot Set.univ (fun x => rad2 x ^ 2) := (rad2_cd.pow 2).contDiffOn
  have c0 : Pot Set.univ (fun _ : X => (1 : ℝ)) := contDiffOn_const
  have l0 : ∀ x, lap (fun _ : X => (1 : ℝ)) x = 0 := fun x => by simp [lap_expand, pd_const]
  refine ⟨⟨(contDiffOn_const.mul c1).add contDiffOn_const, (contDiffOn_const.mul c1).add (contDiffOn_const.mul c2),
    (contDiffOn_const.mul c1).add contDiffOn_const⟩, fun x => ⟨?_, ?_, ?_, ?_⟩⟩
  · unfold Vb; rw [lap_lin isOpen_univ c1 c0 (Set.mem_univ x), lap_rad2, l0]; ring
  · unfold P2b Vb
    rw [lap_lin isOpen_univ c1 c2 (Set.mem_univ x), lap_sq isOpen_univ c1 (Set.mem_univ x), lap_rad2, dot_rad2]; ring
  · unfold Pcb; rw [lap_lin isOpen_univ c1 c0 (Set.mem_univ x), lap_rad2, l0]; ring
  · have h : ∀ i, pd i (Vb c) x = -(2 * Real.pi / 3) * pd i rad2 x := fun i => by
      unfold Vb; rw [pd_lin isOpen_univ c1 c0 (Set.mem_univ x), pd_const]; ring
    have h2 : dot (Vb c) (Vb c) x = 4 * Real.pi ^ 2 / 9 * dot rad2 rad2 x := by
      simp only [dot_expand, h]; ring
    rw [h2, dot_rad2]; ring

/-- The second-order equation (mu = 0, K = 4 pi, gamma = 1) holds on the PPN form for every static source, U being its
Newtonian potential, iff beta = 1, k2 = 4, k3 = 2, k4 = 6: Einstein's values. -/
theorem ppn_static_iff (beta k2 k3 k4 : ℝ) :
    (∀ V r Pi q P2 P3 P4 : X → ℝ, Pot Set.univ V → Pot Set.univ P2 → Pot Set.univ P3 → Pot Set.univ P4 →
      (∀ x, lap V x = -(4 * Real.pi * r x)) → (∀ x, lap P2 x = -(4 * Real.pi * (r x * V x))) →
      (∀ x, lap P3 x = -(4 * Real.pi * (r x * Pi x))) → (∀ x, lap P4 x = -(4 * Real.pi * q x)) →
        ∀ x, A2 (4 * Real.pi) 0 1 V (Nppn beta k2 k3 k4 V P2 P3 P4) r Pi q x = 0) ↔
      beta = 1 ∧ k2 = 4 ∧ k3 = 2 ∧ k4 = 6 := by
  have hp := Real.pi_pos.ne'
  constructor
  · intro h
    have key : ∀ (c a b : ℝ) (x : X), PNX1.eqGrad 1 beta * (16 * Real.pi ^ 2 / 9 * rad2 x) +
        PNX1.eqRU 1 beta k2 * (1 * Vb c x) + PNX1.eqRPi k3 * (1 * a) + PNX1.eqP k4 * b = 0 := by
      intro c a b x
      obtain ⟨⟨h1, h2, h3⟩, hx⟩ := ball_data c a
      obtain ⟨⟨-, -, h4⟩, hy⟩ := ball_data c b
      have e := A2_is_pnx1 (V := Vb c) (r := fun _ => 1) (Pi := fun _ => a) (q := fun _ => b) 1 beta k2 k3 k4
        isOpen_univ h1 h2 h3 h4 (Set.mem_univ x) (hx x).1 (hx x).2.1 (by rw [(hx x).2.2.1, one_mul]) (hy x).2.2.1
      rw [(hx x).2.2.2] at e
      rw [← e]
      exact h _ (fun _ => 1) (fun _ => a) (fun _ => b) _ _ _ h1 h2 h3 h4 (fun x => (hx x).1) (fun x => (hx x).2.1)
        (fun x => by rw [(hx x).2.2.1, one_mul]) (fun x => (hy x).2.2.1) x
    have r0' : rad2 0 = 0 := by simp [rad2]
    have r1 : rad2 (fun i => if i = 1 then 1 else 0) = 1 := by simp [rad2]
    have k1 := key 1 0 0 0
    have k2' := key 0 1 0 0
    have k3' := key 0 0 1 0
    have k4' := key 0 0 0 (fun i => if i = 1 then 1 else 0)
    simp only [Vb, r0', r1, mul_zero, zero_mul, add_zero, zero_add, mul_one, one_mul] at k1 k2' k3' k4'
    rw [k1, zero_mul, add_zero] at k4'
    have g : PNX1.eqGrad 1 beta = 0 := by
      rcases mul_eq_zero.mp k4' with h | h
      · exact h
      · exact absurd h (by positivity)
    unfold PNX1.eqGrad at g
    unfold PNX1.eqRU at k1
    unfold PNX1.eqRPi at k2'
    unfold PNX1.eqP at k3'
    have hb : beta = 1 := by linarith
    subst hb
    refine ⟨rfl, ?_, ?_, ?_⟩ <;> · apply mul_left_cancel₀ hp; linarith
  · rintro ⟨rfl, rfl, rfl, rfl⟩ V r Pi q P2 P3 P4 hV h2 h3 h4 e1 e2 e3 e4 x
    rw [A2_is_pnx1 1 1 4 2 6 isOpen_univ hV h2 h3 h4 (Set.mem_univ x) (e1 x) (e2 x) (e3 x) (e4 x)]
    unfold PNX1.eqGrad PNX1.eqRU PNX1.eqRPi PNX1.eqP
    ring

end OPR4
end
