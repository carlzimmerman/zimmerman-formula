import SRA1_Defs

/-!
# SRA1_Static: action (A)'s matter density on the static spherical configuration (block A and `EPj_static`)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The jet `sj N B p lam x` of the static isotropic configuration is computed slot by slot (`st_G`, `st_T1`, `st_T2`,
`st_P`, `st_dP`, `st_dG`); the inverse metric is diagonal, so its lowered form, metric derivatives and Christoffel
symbols take short closed forms (`st_gl`, `st_dgl`, `st_Gm`), from which the volume factor, Q, the unit normal, the
acceleration, |P| and Pi follow exactly (`st_Sg`, `st_Q`, `st_nu`, `st_A`, `st_Pn`, `st_Pi`).
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {N B p : ℝ → ℝ} {lam : X → ℝ}

/-- the diagonal of the static inverse metric. -/
def st_g (N B : ℝ → ℝ) (x : X) : Fin 4 → ℝ :=
  ![-(N (x 1) ^ 2)⁻¹, (B (x 1) ^ 2)⁻¹, (B (x 1) ^ 2 * x 1 ^ 2)⁻¹, (B (x 1) ^ 2 * x 1 ^ 2 * Real.sin (x 2) ^ 2)⁻¹]

/-- the radial derivatives of the diagonal. -/
def st_e1 (N B : ℝ → ℝ) (x : X) : Fin 4 → ℝ :=
  ![2 * deriv N (x 1) / N (x 1) ^ 3, -(2 * deriv B (x 1) / B (x 1) ^ 3),
    -(2 * (deriv B (x 1) * x 1 + B (x 1)) / (B (x 1) ^ 3 * x 1 ^ 3)),
    -(2 * (deriv B (x 1) * x 1 + B (x 1)) / (B (x 1) ^ 3 * x 1 ^ 3 * Real.sin (x 2) ^ 2))]

/-- all coordinate derivatives of the diagonal. -/
def st_e (N B : ℝ → ℝ) (x : X) (c a : Fin 4) : ℝ :=
  if c = 1 then st_e1 N B x a
  else if c = 2 then (if a = 3 then -(2 * Real.cos (x 2) / (B (x 1) ^ 2 * x 1 ^ 2 * Real.sin (x 2) ^ 3)) else 0)
  else 0

lemma st_G (x : X) : (sj N B p lam x).G = fun a b => if a = b then st_g N B x a else 0 := by
  funext a b
  fin_cases a <;> fin_cases b <;> simp [sj, FEQ1.cj, mat, sGf, scf, st_g]

lemma st_T1 (x : X) : (sj N B p lam x).T1 = fun a => if a = 0 then 1 else 0 := by
  funext a; simp [sj, FEQ1.cj, pdT]

lemma st_T2 (x : X) : (sj N B p lam x).T2 = 0 := by
  funext a b
  have : (fun y => pd b Tc y) = fun _ => if b = 0 then (1:ℝ) else 0 := by funext y; exact pdT b y
  simp only [sj, FEQ1.cj, this, pd_const, Pi.zero_apply]

lemma st_P (x : X) : (sj N B p lam x).P = fun c => if c = 1 then p (x 1) else 0 := rfl

lemma st_lam (x : X) : (sj N B p lam x).lam = lam x := rfl

lemma st_dP (x : X) : (sj N B p lam x).dP = fun b c => if b = 1 ∧ c = 1 then deriv p (x 1) else 0 := by
  funext b c
  simp only [sj, FEQ1.cj, sP]
  by_cases hc : c = 1
  · subst hc
    have e : sP p 1 = fun y => (fun r (_ : ℝ) => p r) (y 1) (y 2) := by funext y; simp [sP]
    rw [e]
    fin_cases b
    · exact (pd0 (fun r (_ : ℝ) => p r) x).trans (by simp)
    · exact (pd1 (fun r (_ : ℝ) => p r) x).trans (by simp)
    · exact (pd2 (fun r (_ : ℝ) => p r) x).trans (by simp)
    · exact (pd3 (fun r (_ : ℝ) => p r) x).trans (by simp)
  · have e : sP p c = fun _ => 0 := by funext y; simp [sP, hc]
    rw [e, pd_const]; simp [hc]

lemma st_dG {x : X} (hN : HasDerivAt N (deriv N (x 1)) (x 1)) (hB : HasDerivAt B (deriv B (x 1)) (x 1))
    (hn : N (x 1) ≠ 0) (hb : B (x 1) ≠ 0) (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) :
    (sj N B p lam x).dG = fun c a b => if a = b then st_e N B x c a else 0 := by
  have hn2 : N (x 1) ^ 2 ≠ 0 := pow_ne_zero 2 hn
  have hb2 : B (x 1) ^ 2 ≠ 0 := pow_ne_zero 2 hb
  have hr2 : x 1 ^ 2 ≠ 0 := pow_ne_zero 2 hr
  have hs2 : Real.sin (x 2) ^ 2 ≠ 0 := pow_ne_zero 2 hs
  have hbr : B (x 1) ^ 2 * x 1 ^ 2 ≠ 0 := mul_ne_zero hb2 hr2
  have hbrs : B (x 1) ^ 2 * x 1 ^ 2 * Real.sin (x 2) ^ 2 ≠ 0 := mul_ne_zero hbr hs2
  funext c a b
  have e : sGf N B a b = fun y => (fun r θ => scf N B r θ a b) (y 1) (y 2) := rfl
  simp only [sj, FEQ1.cj]
  rw [e]
  fin_cases c
  · exact (pd0 (fun r θ => scf N B r θ a b) x).trans (by simp [st_e])
  · refine (pd1 (fun r θ => scf N B r θ a b) x).trans ?_
    fin_cases a <;> fin_cases b <;>
      simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, scf, st_e, st_e1, Matrix.cons_val] <;>
      first | (simp; done) | (simp only [ite_true]; hd_close)
  · refine (pd2 (fun r θ => scf N B r θ a b) x).trans ?_
    fin_cases a <;> fin_cases b <;>
      simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, scf, st_e, st_e1, Matrix.cons_val] <;>
      first | (simp; done) | (simp only [ite_true, ite_false, (by decide : ¬ ((2 : Fin 4) = 1))]; hd_close)
  · exact (pd3 (fun r θ => scf N B r θ a b) x).trans (by simp [st_e])

/-! ## Diagonal jets -/

lemma st_gl {G : M4} {g : Fin 4 → ℝ} (hG : G = fun a b => if a = b then g a else 0) (hg : ∀ a, g a ≠ 0)
    (a b : Fin 4) : gl G a b = if a = b then (g a)⁻¹ else 0 := by
  subst hG
  have h0 := hg 0; have h1 := hg 1; have h2 := hg 2; have h3 := hg 3
  fin_cases a <;> fin_cases b <;> simp [gl, cof, det4, Matrix.cons_val] <;> field_simp

lemma st_dgl {j : Jet} {g : Fin 4 → ℝ} {e : Fin 4 → Fin 4 → ℝ}
    (hG : j.G = fun a b => if a = b then g a else 0) (hg : ∀ a, g a ≠ 0)
    (hdG : j.dG = fun c a b => if a = b then e c a else 0) (c a b : Fin 4) :
    j.dgl c a b = if a = b then -(e c a * ((g a)⁻¹) ^ 2) else 0 := by
  unfold Jet.dgl
  simp only [st_gl hG hg, hdG]
  fin_cases a <;> fin_cases b <;> simp [Fin.sum_univ_four] <;> ring

lemma st_Gm {j : Jet} {g : Fin 4 → ℝ} (hG : j.G = fun a b => if a = b then g a else 0) (a b c : Fin 4) :
    j.Gm a b c = g a * (j.dgl b a c + j.dgl c a b - j.dgl a b c) / 2 := by
  unfold Jet.Gm
  rw [hG]
  fin_cases a <;> simp [Fin.sum_univ_four]

/-! ## The static jet -/

section jet
variable {x : X}

lemma st_g_ne (hn : N (x 1) ≠ 0) (hb : B (x 1) ≠ 0) (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) (a : Fin 4) :
    st_g N B x a ≠ 0 := by
  fin_cases a <;> simp [st_g, hn, hb, hr, hs]

lemma st_det (hn : N (x 1) ≠ 0) (hb : B (x 1) ≠ 0) (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) :
    det4 (sj N B p lam x).G = -((N (x 1) * B (x 1) ^ 3 * x 1 ^ 2 * Real.sin (x 2)) ^ 2)⁻¹ := by
  rw [st_G]
  simp [det4, st_g]
  field_simp

lemma st_Sg (hn : 0 < N (x 1)) (hb : 0 < B (x 1)) (hr : 0 < x 1) (hs : 0 < Real.sin (x 2)) :
    Sg (sj N B p lam x).G = N (x 1) * B (x 1) ^ 3 * x 1 ^ 2 * Real.sin (x 2) := by
  unfold Sg
  rw [st_det hn.ne' hb.ne' hr.ne' hs.ne', neg_neg, ← inv_pow, Real.sqrt_sq (by positivity), inv_inv]

lemma st_Q (hn : 0 < N (x 1)) : (sj N B p lam x).Q = (N (x 1))⁻¹ := by
  unfold Jet.Q Qf
  rw [st_G, st_T1]
  simp [st_g, Real.sqrt_inv, Real.sqrt_sq hn.le]

lemma st_nl (hn : 0 < N (x 1)) (a : Fin 4) : (sj N B p lam x).nl a = if a = 0 then -N (x 1) else 0 := by
  unfold Jet.nl
  rw [st_Q hn, st_T1]
  by_cases ha : a = 0 <;> simp [ha]

lemma st_nu (hn : 0 < N (x 1)) (a : Fin 4) : (sj N B p lam x).nu a = if a = 0 then (N (x 1))⁻¹ else 0 := by
  unfold Jet.nu
  simp only [st_nl hn, st_G]
  have := hn.ne'
  fin_cases a <;> simp [Fin.sum_univ_four, st_g] <;> field_simp

lemma st_A (hN : HasDerivAt N (deriv N (x 1)) (x 1)) (hB : HasDerivAt B (deriv B (x 1)) (x 1))
    (hn : 0 < N (x 1)) (hb : 0 < B (x 1)) (hr : 0 < x 1) (hs : 0 < Real.sin (x 2)) (m : Fin 4) :
    (sj N B p lam x).A m = if m = 1 then deriv N (x 1) / N (x 1) else 0 := by
  have hG := st_G (N := N) (B := B) (p := p) (lam := lam) x
  have hg := st_g_ne hn.ne' hb.ne' hr.ne' hs.ne'
  have hdG := st_dG (p := p) (lam := lam) hN hB hn.ne' hb.ne' hr.ne' hs.ne'
  have hn' := hn.ne'
  unfold Jet.A Jet.dnl Jet.dQ
  simp only [st_nu hn, st_nl hn, st_Q hn, st_T1, st_T2, st_Gm hG, st_dgl hG hg hdG, hdG, hG]
  fin_cases m <;> simp [Fin.sum_univ_four, st_e, st_e1, st_g] <;> field_simp <;> ring

lemma st_Pn (hb : 0 < B (x 1)) : (sj N B p lam x).Pn = |p (x 1)| / B (x 1) := by
  unfold Jet.Pn
  have h : (∑ a, ∑ b, (sj N B p lam x).G a b * (sj N B p lam x).P a * (sj N B p lam x).P b)
      = (p (x 1) / B (x 1)) ^ 2 := by
    rw [st_G, st_P]
    simp [Fin.sum_univ_four, st_g]
    ring
  rw [h, Real.sqrt_sq_eq_abs, abs_div, abs_of_pos hb]

lemma st_Pi (hN : HasDerivAt N (deriv N (x 1)) (x 1)) (hB : HasDerivAt B (deriv B (x 1)) (x 1))
    (hn : 0 < N (x 1)) (hb : 0 < B (x 1)) (hr : 0 < x 1) (hs : 0 < Real.sin (x 2)) :
    (sj N B p lam x).Pi = PiS B p (x 1) := by
  have hG := st_G (N := N) (B := B) (p := p) (lam := lam) x
  have hg := st_g_ne hn.ne' hb.ne' hr.ne' hs.ne'
  have hdG := st_dG (p := p) (lam := lam) hN hB hn.ne' hb.ne' hr.ne' hs.ne'
  have hn' := hn.ne'
  have hb' := hb.ne'
  have hr' := hr.ne'
  have hs' := hs.ne'
  unfold Jet.Pi
  simp only [st_A hN hB hn hb hr hs, st_Gm hG, st_dgl hG hg hdG, hG, st_P, st_dP]
  simp [Fin.sum_univ_four, st_e, st_e1, st_g, PiS]
  field_simp
  ring

end jet

/-! ## From SData -/

lemma st_hasDeriv {f : ℝ → ℝ} (hU : IsOpen U) (hf : ContDiffOn ℝ ∞ f U) {r : ℝ} (hr : r ∈ U) :
    HasDerivAt f (deriv f r) r :=
  ((hf.differentiableOn (by simp)).differentiableAt (hU.mem_nhds hr)).hasDerivAt

lemma st_background (hS : SData U N B) : Background (D6 U) (sGf N B) where
  hU := isOpen_D6 hS.hU
  smooth := by
    intro a b y hy
    refine ContDiffAt.contDiffWithinAt ?_
    have hN1 : ContDiffAt ℝ ∞ N (y 1) := hS.N_smooth.contDiffAt (hS.hU.mem_nhds hy.1)
    have hB1 : ContDiffAt ℝ ∞ B (y 1) := hS.B_smooth.contDiffAt (hS.hU.mem_nhds hy.1)
    have h1 : ContDiffAt ℝ ∞ (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
    have hN : ContDiffAt ℝ ∞ (fun y : X => N (y 1)) y := hN1.comp y h1
    have hB : ContDiffAt ℝ ∞ (fun y : X => B (y 1)) y := hB1.comp y h1
    have hn : N (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 (hS.N_pos _ hy.1).ne'
    have hb2 : B (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 (hS.B_pos _ hy.1).ne'
    have hr2 : y 1 ^ 2 ≠ 0 := pow_ne_zero 2 (hS.pos _ hy.1).ne'
    have hs2 : Real.sin (y 2) ^ 2 ≠ 0 := pow_ne_zero 2 hy.2.ne'
    have hbr : B (y 1) ^ 2 * y 1 ^ 2 ≠ 0 := mul_ne_zero hb2 hr2
    have hbrs : B (y 1) ^ 2 * y 1 ^ 2 * Real.sin (y 2) ^ 2 ≠ 0 := mul_ne_zero hbr hs2
    show ContDiffAt ℝ ∞ (fun y : X => scf N B (y 1) (y 2) a b) y
    fin_cases a <;> fin_cases b <;> simp only [scf, Matrix.cons_val, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk] <;>
      fun_prop (disch := assumption)
  symm := by
    intro a b x _
    fin_cases a <;> fin_cases b <;> simp [sGf, scf]
  det := by
    intro x hx
    have hn := hS.N_pos _ hx.1
    have hb := hS.B_pos _ hx.1
    have hr := hS.pos _ hx.1
    have hs := hx.2
    show det4 (sj N B (fun _ => 0) (fun _ => 0) x).G < 0
    rw [st_det hn.ne' hb.ne' hr.ne' hs.ne']
    have : 0 < ((N (x 1) * B (x 1) ^ 3 * x 1 ^ 2 * Real.sin (x 2)) ^ 2)⁻¹ := by positivity
    linarith

lemma st_witness : SData (Set.Ioi 0) Nw Bw where
  hU := isOpen_Ioi
  pos := fun _ hr => hr
  N_smooth := by
    intro r hr
    have h : r + 1 ≠ 0 := by have : (0:ℝ) < r := hr; linarith
    refine ContDiffAt.contDiffWithinAt ?_
    unfold Nw; fun_prop (disch := assumption)
  B_smooth := by
    intro r hr
    have h : r + 1 ≠ 0 := by have : (0:ℝ) < r := hr; linarith
    refine ContDiffAt.contDiffWithinAt ?_
    unfold Bw; fun_prop (disch := assumption)
  N_pos := by
    intro r hr
    have h0 : (0:ℝ) < r := hr
    have : 1 / (r + 1) < 1 := by rw [div_lt_one (by linarith)]; linarith
    unfold Nw; linarith
  B_pos := by
    intro r hr
    have h0 : (0:ℝ) < r := hr
    unfold Bw; exact add_pos one_pos (div_pos one_pos (by linarith))


/-! ## The frozen statements -/

/-- A1: the static configuration's metric is an HIL1 background on the chart domain D6 U. -/
theorem sGf_background (hS : SData U N B) : Background (D6 U) (sGf N B) := by exact st_background hS

/-- A2: sqrt(-g) = N B^3 r^2 sin theta. -/
theorem sq_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) :
    sq (sGf N B) x = N (x 1) * B (x 1) ^ 3 * x 1 ^ 2 * Real.sin (x 2) := by
  have hn := hS.N_pos _ hx.1
  have hb := hS.B_pos _ hx.1
  have hr := hS.pos _ hx.1
  have hs := hx.2
  have hN := st_hasDeriv hS.hU hS.N_smooth hx.1
  have hB := st_hasDeriv hS.hU hS.B_smooth hx.1
  exact st_Sg (p := fun _ => 0) (lam := fun _ => 0) hn hb hr hs

/-- A3: Q = 1/N (the clock tau = t). -/
theorem Q_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) : (sj N B p lam x).Q = (N (x 1))⁻¹ := by
  exact st_Q (hS.N_pos _ hx.1)

/-- A3: n^a = (1/N, 0, 0, 0). -/
theorem nu_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) (c : Fin 4) :
    (sj N B p lam x).nu c = if c = 0 then (N (x 1))⁻¹ else 0 := by
  exact st_nu (hS.N_pos _ hx.1) c

/-- A4: the clock's acceleration A_m = (0, N'/N, 0, 0) (from the jet's Christoffel symbols and dQ, exactly). -/
theorem A_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) (m : Fin 4) :
    (sj N B p lam x).A m = if m = 1 then deriv N (x 1) / N (x 1) else 0 := by
  have hn := hS.N_pos _ hx.1
  have hb := hS.B_pos _ hx.1
  have hr := hS.pos _ hx.1
  have hs := hx.2
  have hN := st_hasDeriv hS.hU hS.N_smooth hx.1
  have hB := st_hasDeriv hS.hU hS.B_smooth hx.1
  exact st_A hN hB hn hb hr hs m

/-- A5: |P| = |p|/B. -/
theorem Pn_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) : (sj N B p lam x).Pn = |p (x 1)| / B (x 1) := by
  exact st_Pn (hS.B_pos _ hx.1)

/-- A5: Pi = p'/B^2 + 2p/(r B^2) + p B'/B^3 (no differentiability of p needed: both sides read `deriv p`). -/
theorem Pi_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) : (sj N B p lam x).Pi = PiS B p (x 1) := by
  have hn := hS.N_pos _ hx.1
  have hb := hS.B_pos _ hx.1
  have hr := hS.pos _ hx.1
  have hs := hx.2
  have hN := st_hasDeriv hS.hU hS.N_smooth hx.1
  have hB := st_hasDeriv hS.hU hS.B_smooth hx.1
  exact st_Pi hN hB hn hb hr hs

/-- A6 (main of block A): the record's matter density on the static configuration, exactly, for every W, F, gam, lam:
sqrt(-g)[mu^2 (Q-1)^2/(2K) + P.A - W(K|P|) - gam F(Pi) + lam n.P]
  = sin theta * N B^3 r^2 [mu^2 (1/N - 1)^2/(2K) + p N'/(N B^2) - W(K|p|/B) - gam F(Pi)]. -/
theorem Ldens_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) (mu gam K : ℝ) (W F : ℝ → ℝ) :
    Ldens mu gam K W F (sj N B p lam x) =
      Real.sin (x 2) * lmat mu gam K W F (x 1) (N (x 1)) (deriv N (x 1)) (B (x 1)) (p (x 1)) (PiS B p (x 1)) := by
  have hn := hS.N_pos _ hx.1
  have hb := hS.B_pos _ hx.1
  have hr := hS.pos _ hx.1
  have hs := hx.2
  have hN := st_hasDeriv hS.hU hS.N_smooth hx.1
  have hB := st_hasDeriv hS.hU hS.B_smooth hx.1
  have hW : K * (|p (x 1)| / B (x 1)) = K * |p (x 1)| / B (x 1) := (mul_div_assoc _ _ _).symm
  have hn' := hn.ne'
  have hb' := hb.ne'
  unfold Ldens
  rw [st_Sg hn hb hr hs, st_Q hn, st_Pn hb, st_Pi hN hB hn hb hr hs, hW]
  simp only [st_G, st_P, st_A hN hB hn hb hr hs, st_nu hn, st_lam]
  simp [st_g, lmat]
  field_simp

/-- A7: the multiplier density vanishes on the static configuration (P_0 = 0). -/
theorem Elamj_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) : Elamj (sj N B p lam x) = 0 := by
  unfold Elamj
  simp [st_nu (hS.N_pos _ hx.1), st_P]

/-- A-witness: the class SData has a non-flat member, N = 2 - 1/(r+1), B = 1 + 1/(r+1) on r > 0. -/
theorem witness_SData : SData (Set.Ioi 0) Nw Bw := by exact st_witness

/-- A-witness: its lapse gradient is not zero (so A != 0 and p* != 0 there). -/
theorem witness_deriv : deriv Nw 1 = 1 / 4 ∧ deriv Bw 1 = -(1 / 4) := by
  constructor
  · unfold Nw; hd_close
  · unfold Bw; hd_close

/-- B4: E_P on the static configuration: c = 0 gives sqrt(-g) lam/N, c = 1 gives
sqrt(-g)(N'/N - a0 K p/(a0 - K|p|/B))/B^2, c = 2, 3 give 0. -/
theorem EPj_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) (a0 K : ℝ) (c : Fin 4) :
    EPj a0 K (sj N B p lam x) c =
      sq (sGf N B) x * (if c = 0 then lam x / N (x 1)
        else if c = 1 then (deriv N (x 1) / N (x 1) - a0 * K * p (x 1) / (a0 - K * (|p (x 1)| / B (x 1)))) / B (x 1) ^ 2
        else 0) := by
  have hn := hS.N_pos _ hx.1
  have hb := hS.B_pos _ hx.1
  have hr := hS.pos _ hx.1
  have hs := hx.2
  have hN := st_hasDeriv hS.hU hS.N_smooth hx.1
  have hB := st_hasDeriv hS.hU hS.B_smooth hx.1
  have hn' := hn.ne'
  have hb' := hb.ne'
  have hq : sq (sGf N B) x = Sg (sj N B p lam x).G := rfl
  unfold EPj
  rw [hq, st_Sg hn hb hr hs, st_Pn hb]
  simp only [st_G, st_P, st_A hN hB hn hb hr hs, st_nu hn, st_lam]
  fin_cases c <;> simp [Fin.sum_univ_four, st_g] <;> field_simp <;> (try ring_nf) <;> simp

end SRA1
end
