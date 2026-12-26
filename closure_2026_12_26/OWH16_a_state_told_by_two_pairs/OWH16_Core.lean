import OWH16_Least
/-! OWH16, proofs, part 5: the state has the least volume (W2), summed over the slice. Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH16
open OWH15

variable {Ω : Type} [MeasurableSpace Ω] {K : ℕ} {S : Shape Ω} {r : Rule} {G : Given S K}

/-- the numbers of the two slices: how much the threshold's change can cost -/
lemma cost {tau : ℝ} (hs : r.Slow tau) (X Z : Held S r G) (v1 : 0 < room S X.phi) (v2 : 0 < room S Z.phi) (hV : room S Z.phi ≤ room S X.phi) (x : Ω) :
    Z.law.wt ‖X.F x‖ - X.law.wt ‖X.F x‖ ≤ tau * (room S X.phi / room S Z.phi - 1) * (‖X.F x‖ * ‖X.p1 x‖) := by
  set V1 := room S X.phi
  set V2 := room S Z.phi
  have w0 : 0 ≤ V1 / V2 - 1 := by rw [sub_nonneg, le_div_iff₀ v2]; linarith
  have fp : 0 ≤ ‖X.F x‖ * ‖X.p1 x‖ := by positivity
  rcases eq_or_lt_of_le G.hq with q | q
  · have : Z.law = X.law := by show r.law (G.qa / V2) = r.law (G.qa / V1); rw [← q, zero_div, zero_div]
    rw [this, sub_self]; exact mul_nonneg (mul_nonneg hs.1 w0) fp
  · have m1 : 0 < G.qa / V1 := div_pos q v1
    have m12 : G.qa / V1 ≤ G.qa / V2 := div_le_div_of_nonneg_left q.le v2 hV
    have h := heavier hs m1.le m12 (X.fit x)
    refine le_of_mul_le_mul_right ?_ m1
    refine h.trans (le_of_eq ?_)
    field_simp

/-- EVERYTHING AT ONE PLACE. gZ, gX: the two energy conditions tested with N p/g and N p; gC: the clock's with 4u; dX, dZ: Gauss with Y; dH: Gauss with Y H -/
lemma pt_all {X : State S r G} {Z : Held S r G} {m M y q tau : ℝ} {x : Ω} {g u H E t : ℝ} {gu f1 f2 gYH : Vec}
    (hm : 0 < m) (hc : m ≤ (X.N : Ω → ℝ) x ∧ (X.N : Ω → ℝ) x ≤ M) (hy : -y ≤ (X.Y : Ω → ℝ) x ∧ (X.Y : Ω → ℝ) x ≤ 0) (hb : X.bend x = Z.bend x)
    (hn : 0 ≤ X.nu) (hnn : X.nu ≤ Z.nu) (hg : g = Real.exp u) (hZ : (Z.phi : Ω → ℝ) x = (X.phi : Ω → ℝ) x * g) (hE : E = g ^ 4) (hH : H = E - 1 - 4 * u + t * E)
    (hv : S.grad Z.phi x = g • (S.grad X.phi x + (X.phi : Ω → ℝ) x • gu)) (h1 : f1 = g⁻¹ • ((X.phi : Ω → ℝ) x • S.grad X.N x + (X.N : Ω → ℝ) x • S.grad X.phi x - ((X.N : Ω → ℝ) x * (X.phi : Ω → ℝ) x) • gu))
    (h2 : f2 = (X.phi : Ω → ℝ) x • S.grad X.N x + (X.N : Ω → ℝ) x • S.grad X.phi x) (hYH : gYH = (X.Y : Ω → ℝ) x • ((4 * (E - 1) + 4 * (t * E)) • gu) + H • S.grad X.Y x)
    (ht : Z.law.wt ‖X.F x‖ - X.law.wt ‖X.F x‖ ≤ t * (‖X.F x‖ * ‖X.p1 x‖)) (t0 : 0 ≤ t) (tl : t ≤ tau * q ^ 3) (hq1 : 1 ≤ q ^ 2) (hEq : E ≤ q ^ 2) (hS : 64 * y ^ 2 * q ^ 2 * toll q tau ≤ m ^ 2) :
    (8 * ⟪S.grad Z.phi x, f1⟫ + Z.src x * ((X.N : Ω → ℝ) x * ((X.phi : Ω → ℝ) x * g⁻¹))) - (8 * ⟪S.grad X.phi x, f2⟫ + X.src x * ((X.N : Ω → ℝ) x * (X.phi : Ω → ℝ) x))
      - (2 * (X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, (4 : ℝ) • gu⟫ + (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * (X.Y : Ω → ℝ) x) * (4 * u))
      + 4 * r.a * ((⟪X.P x, S.grad X.Y x⟫ + (G.s x - X.nu * (X.phi : Ω → ℝ) x ^ 6) * (X.Y : Ω → ℝ) x) - (⟪Z.P x, S.grad X.Y x⟫ + (G.s x - Z.nu * (Z.phi : Ω → ℝ) x ^ 6) * (X.Y : Ω → ℝ) x))
      + 8 * r.a * (⟪X.P x, gYH⟫ + (G.s x - X.nu * (X.phi : Ω → ℝ) x ^ 6) * ((X.Y : Ω → ℝ) x * H))
      ≤ G.be * M * ((X.phi : Ω → ℝ) x ^ 6 * psi u) + (8 * (r.a * X.nu * y) + 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau * X.law.D0 ^ 2 / m) * ((X.phi : Ω → ℝ) x ^ 6 * H)
        - 2 * r.a ^ 2 * r.eps * ((X.N : Ω → ℝ) x * (X.phi : Ω → ℝ) x ^ 6 * g ^ 4 * ‖X.F x - Z.F x‖ ^ 2) := by
  have p0 := X.pos x
  have g0 : 0 < g := by rw [hg]; exact Real.exp_pos _
  have pw : ∀ n : ℕ, g ^ n = Real.exp (n * u) := fun n => by rw [hg, ← Real.exp_nat_mul]
  have e4 : g ^ 4 = Real.exp (4 * u) := by rw [pw]; norm_num
  have e6 : g ^ 6 = Real.exp (6 * u) := by rw [pw]; norm_num
  have e8 : (g ^ 8)⁻¹ = Real.exp (-(8 * u)) := by rw [pw, Real.exp_neg]; norm_num
  have ps : psi u = g ^ 4 - 1 - 4 * u := by rw [psi, e4]
  have ps0 := psi_nonneg u
  have ep : 0 < E := by rw [hE]; positivity
  have H0 : 0 ≤ H := by rw [hH, hE]; have := mul_nonneg t0 ep.le; rw [hE] at this; linarith
  have k0 : 0 ≤ toll q tau := by
    rw [toll]; have : 0 ≤ tau * q ^ 3 := t0.trans tl
    linarith
  -- the slopes and the rest
  have G1 := pt_grad (gN := S.grad X.N x) g0.ne' hv h1 h2
  have rZ : Z.src x = S.R x * ((X.phi : Ω → ℝ) x * g) - ‖X.bend x‖ ^ 2 / ((X.phi : Ω → ℝ) x * g) ^ 7 + G.be * ((X.phi : Ω → ℝ) x * g) ^ 5
      - (4 * r.a ^ 2 * (‖(((X.phi : Ω → ℝ) x * g) ^ 4)⁻¹ • Z.P x‖ * ‖Z.F x‖ - Z.law.wt ‖Z.F x‖) + 2 * G.rho ((X.phi : Ω → ℝ) x * g) x) * ((X.phi : Ω → ℝ) x * g) ^ 5 := by rw [Held.src, Held.p1, hZ, hb]
  have G2 := pt_rest p0 g0 (S.R x) (‖X.bend x‖ ^ 2) G.be ((X.N : Ω → ℝ) x) (4 * r.a ^ 2 * (‖X.p1 x‖ * ‖X.F x‖ - X.law.wt ‖X.F x‖) + 2 * G.rho ((X.phi : Ω → ℝ) x) x)
    (4 * r.a ^ 2 * (‖(((X.phi : Ω → ℝ) x * g) ^ 4)⁻¹ • Z.P x‖ * ‖Z.F x‖ - Z.law.wt ‖Z.F x‖) + 2 * G.rho ((X.phi : Ω → ℝ) x * g) x)
  rw [← rZ] at G2
  have rX : X.src x = S.R x * (X.phi : Ω → ℝ) x - ‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 7 + G.be * (X.phi : Ω → ℝ) x ^ 5
      - (4 * r.a ^ 2 * (‖X.p1 x‖ * ‖X.F x‖ - X.law.wt ‖X.F x‖) + 2 * G.rho ((X.phi : Ω → ℝ) x) x) * (X.phi : Ω → ℝ) x ^ 5 := rfl
  rw [← rX] at G2
  have fz : (Z.law).Fits (Z.F x) ((((X.phi : Ω → ℝ) x * g) ^ 4)⁻¹ • Z.P x) := by have := Z.fits x; rwa [hZ] at this
  have N0 : 0 < (X.N : Ω → ℝ) x := hm.trans_le hc.1
  have G3 := pt_push (L := X.law) (L' := Z.law) (P := X.P x) (P' := Z.P x) (F' := Z.F x) (a := r.a) (N := (X.N : Ω → ℝ) x) (u := u) (t := t) p0 g0 N0 rfl (X.fits x) fz (by rw [← ps]; exact ps0) ht (X.slope x)
  have gr : (|E - 1| + t * E) ^ 2 ≤ 2 * q ^ 2 * toll q tau * H := by
    have := pt_growth (psi := psi u) ep hEq hq1 ps0 (by rw [hE, e4]; exact sq_psi hq1 (by rw [← e4, ← hE]; exact hEq)) t0 tl
    rw [hH, toll]; rw [ps, ← hE] at this; linarith
  have G4 := pt_weight (L := X.law) (s := G.s x) (nu := X.nu) p0 r.ha hm hc.1 H0 k0 (X.fits x) (X.slope x) hYH hy.1 hy.2 (G.hs x) hn (mul_nonneg t0 ep.le) gr hS
  have G5 := matter G p0 hg x
  have G6 := low_eight u
  rw [← e8] at G6
  have G7 := psi_six u
  rw [← e6] at G7
  rw [real_inner_smul_right, hZ]
  set p := (X.phi : Ω → ℝ) x
  set N := (X.N : Ω → ℝ) x
  set Y := (X.Y : Ω → ℝ) x
  have p6 : 0 < p ^ 6 := by positivity
  -- each piece with its sign
  have B1 : p ^ 6 * N * (‖X.bend x‖ ^ 2 / p ^ 12 * (1 - (g ^ 8)⁻¹ - 8 * u)) ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos (by positivity) (mul_nonpos_of_nonneg_of_nonpos (by positivity) G6)
  have B2 : p ^ 6 * N * (G.be * psi u) ≤ G.be * M * (p ^ 6 * psi u) := by
    have := mul_le_mul_of_nonneg_right hc.2 (show 0 ≤ G.be * (p ^ 6 * psi u) by have := G.hbe; positivity)
    linarith
  have B3 := mul_le_mul_of_nonneg_left G5 (show 0 ≤ p ^ 6 * N * 2 by positivity)
  have B4 : 0 ≤ (N - m) * (p ^ 2 * ‖gu‖ ^ 2) := mul_nonneg (sub_nonneg.2 hc.1) (by positivity)
  have B5 : r.a * p ^ 6 * Y * ((Z.nu - X.nu) * g ^ 6 + X.nu * (g ^ 6 - 1 - 6 * u)) ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos (mul_nonneg r.ha.le p6.le) hy.2) (add_nonneg (mul_nonneg (sub_nonneg.2 hnn) (by positivity)) (mul_nonneg hn (by linarith)))
  have wd : X.well x = 2 * ‖X.bend x‖ ^ 2 / p ^ 12 + G.be + G.rho p x + G.str p x + 4 * r.a ^ 2 * X.law.wt ‖X.F x‖ := rfl
  have p1e : X.p1 x = (p ^ 4)⁻¹ • X.P x := rfl
  have Qe : 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau * X.law.D0 ^ 2 / m = 4 * (16 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau * X.law.D0 ^ 2 / m) := by ring
  rw [wd, Qe]
  rw [← p1e] at G3 G4
  have He : H = g ^ 4 - 1 - 4 * u + t * g ^ 4 := by rw [hH, hE]
  rw [← He] at G3
  rw [ps] at B2 ⊢
  have eps' : X.law.eps = r.eps := rfl
  rw [eps'] at G3
  have D1 : 2 * ‖X.bend x‖ ^ 2 / p ^ 12 = 2 * (‖X.bend x‖ ^ 2 / p ^ 12) := by ring
  rw [D1]
  set A := ‖X.bend x‖ ^ 2 / p ^ 12
  set C16 := 16 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau * X.law.D0 ^ 2 / m
  clear_value A C16 p N Y
  linarith

end OWH16
