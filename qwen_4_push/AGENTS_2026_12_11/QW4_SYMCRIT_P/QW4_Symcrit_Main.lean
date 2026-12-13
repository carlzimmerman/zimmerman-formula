import QW4_Symcrit_Defs

/-!
# QW4_SYMCRIT_P main: the static metric and clock equations at P != 0, every slot independent, boundary terms kept

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Every theorem below is a closed-form identity among the exact per-sin(theta) densities and slot partials of
`BHS1.A6.Ldens` and `HIL1.LEH` on the general static spherical chart (see `QW4_Symcrit_Defs.lean` and
`qw4_symcrit_derive.py`). The four `flux_*` theorems write the first variation with every boundary term kept:
the partial sum equals the Euler-Lagrange expression times the variation plus the exact r-derivative of the
explicit flux `FF0 * df + FF1 * df'`, with `dFF0 = d/dr FF0`, `dFF1 = d/dr FF1` closed forms (no term dropped).
The `*_proj` theorems identify each reduced equation with the corresponding component of the record's 4-D metric
Euler-Lagrange operator (see `proj00`, `proj11`, `proj22`, `proj33p` in the defs; the link of those closed forms to
`HIL1.RicG`/`EinG` is the named step `Rs3_link`, reported in REPORT.md). The `EBiso_*` theorems give the exact
isotropic-gauge (two-slot) form and the exact term by which it differs from the rr component.
-/

noncomputable section
namespace QW4SP
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

set_option linter.unusedVariables false

/-! ## 1. Boundary terms kept: the flux identity for each slot -/

theorem flux_N3 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 dn dn1 dn2 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    pN0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn
      + pN1 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn1
      + pN2 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn2
    = EN Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dn
      + (dFFN0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dn
        + FFN0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dn1)
      + (dFFN1 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dn1
        + pN2 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dn2) := by
  simp only [pN0, pN1, pN2, EN, dFFN0, FFN0, dFFN1]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

theorem flux_B3 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 db db1 db2 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    pB0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * db
      + pB1 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * db1
      + pB2 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * db2
    = EB Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * db
      + (dFFB0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * db
        + FFB0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * db1)
      + (dFFB1 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * db1
        + pB2 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * db2) := by
  simp only [pB0, pB1, pB2, EB, dFFB0, FFB0, dFFB1]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

theorem flux_R3 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 drr drr1 drr2 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    pR0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * drr
      + pR1 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * drr1
      + pR2 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * drr2
    = ER Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * drr
      + (dFFR0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * drr
        + FFR0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * drr1)
      + (dFFR1 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * drr1
        + pR2 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * drr2) := by
  simp only [pR0, pR1, pR2, ER, dFFR0, FFR0, dFFR1]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

/-- the radial profile enters algebraically at gam = 0: the p-slot first variation is `pP0 dp`, with zero flux. -/
theorem flux_p3 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 dp : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    pP0 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp * dp
    = Ep Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 * dp := by
  simp only [pP0, Ep]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

/-! ## 2. The reduced equations are the components of the record's 4-D metric EL operator -/

theorem EN_proj (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    EN Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1
      = (2 / n ^ 3) * proj00 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 := by
  simp only [EN, proj00]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

theorem EB_proj (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    EB Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1
      = (-2 / b ^ 3) * proj11 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 := by
  simp only [EB, proj11]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

theorem ER_proj (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    ER Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1
      = (-2 / rr ^ 3) * (proj22 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1
        + proj33p Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1) := by
  simp only [ER, proj22, proj33p]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

/-- the B equation in the general static chart IS the rr component (no gauge fixing, no R term). -/
theorem EB_rr_exact (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : rr ≠ 0) :
    EB Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1
      + (2 / b ^ 3) * proj11 Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 = 0 := by
  simp only [EB, proj11]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

/-! ## 3. The isotropic gauge (two slots, R = B r) and the exact difference -/

/-- the two-slot isotropic B equation equals the conformal combination of the rr and theta-theta components:
`EB_iso = -(2/B^3) (E_11 + (B^2/R^2)(E_22 + E_33/sin^2))` at R = B r. -/
theorem EBiso_proj (Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : r ≠ 0) :
    EBiso Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1
      + (2 / b ^ 3) * (proj11 Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1
        + (b ^ 2 / (b * r) ^ 2) * (proj22 Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1
          + proj33p Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1)) = 0 := by
  simp only [EBiso, EB, ER, proj11, proj22, proj33p]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

/-- the exact difference of the naive two-slot claim from the true isotropic B equation: the missing term is the
angular combination, `-(2/(B^3 r^2)) (E_22 + E_33/sin^2)`. -/
theorem EBiso_naive_diff (Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0) (hn : n ≠ 0) (hrr : r ≠ 0) :
    EBiso Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1
      + (2 / b ^ 3) * proj11 Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1
      = -((2 / (b ^ 3 * r ^ 2)) * (proj22 Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1
          + proj33p Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1)) := by
  simp only [EBiso, EB, ER, proj11, proj22, proj33p]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

/-! ## 4. The clock equation is a total derivative (identically zero at lambda = 0) -/

/-- the clock Euler-Lagrange expression (per sin theta) at the static jet: `etau3`. -/
theorem Etau_static_zero (r n n1 b b1 rr rr1 pp pp1 : ℝ) :
    etau3 0 r n n1 b b1 rr rr1 pp pp1 = 0 := by
  simp only [etau3]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

/-- with lambda = 0 the clock equation vanishes for every N, B, R, p (P != 0 included): no independent clock ODE. -/
theorem Etau_static_zero_all (r n n1 b b1 rr rr1 pp pp1 : ℝ) :
    etau3 0 r n n1 b b1 rr rr1 pp pp1 = 0 ∧ (0 : ℝ) * (n ^ 2 * rr ^ 2 * pp / b) = 0 := by
  refine ⟨?_, by ring1⟩
  simp only [etau3]
  try (first | (field_simp [hK, hb, hn, hrr]; ring1) | ring_nf)

/-! ## 5. The P equation is SRA1's pstar -/

/-- the p-slot equation with `W'(K p / B) = a0 p / (K (a0 - K p / B))` (the record's W = Wlaw) is
`R^2 / B * (N' - B K N W') = R^2 n / b * (n1/n - a0 K p/(a0 - K p/B))`; its vanishing is SRA1's P equation. -/
theorem Ep_law_form (Lam mu a0 K r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) (hK : K ≠ 0) (hb : b ≠ 0)
    (hn : n ≠ 0) (ha : a0 - K * pp / b ≠ 0) :
    Ep Lam mu K (a0 * pp / b) (a0 * pp / (b * (a0 - K * pp / b))) r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1
      = (rr ^ 2 * n / b) * (n1 / n - a0 * K * pp / (a0 - K * pp / b)) := by
  simp only [Ep]
  field_simp [hK, hb, hn, ha]
  ring

/-- `Ep = 0` iff SRA1's P equation `N'/N = a0 K p/(a0 - K p/B)` holds (p > 0 on the positive branch);
with SRA1's `P_eq_iff` (proved in that lane) the right-hand side is `p = pstar a0 K N N' B`. -/
theorem Ep_iff_Peq (Lam mu a0 K r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ)
    (ha : 0 < a0) (hK : 0 < K) (hn : 0 < n) (hb : 0 < b) (hrr : rr ≠ 0) (hp : 0 < pp)
    (hdom : K * |pp| / b < a0) :
    Ep Lam mu K (a0 * pp / b) (a0 * pp / (b * (a0 - K * |pp| / b))) r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 = 0
      ↔ n1 / n - a0 * K * pp / (a0 - K * |pp| / b) = 0 := by
  have hK' : K ≠ 0 := hK.ne'
  have hb' : b ≠ 0 := hb.ne'
  have habs : |pp| = pp := abs_of_pos hp
  have hden : a0 - K * pp / b ≠ 0 := by
    have h : K * pp / b < a0 := by simpa [habs] using hdom
    intro h0
    have : K * pp / b = a0 := (sub_eq_zero.mp h0).symm
    linarith
  have hform := Ep_law_form Lam mu a0 K r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 hK' hb' hn.ne' hden
  rw [habs]
  rw [hform]
  have hcoef : (rr ^ 2 * n / b) ≠ 0 := div_ne_zero (mul_ne_zero (pow_ne_zero 2 hrr) hn.ne') hb'
  have hsplit : (rr ^ 2 * n / b) * (n1 / n - a0 * K * pp / (a0 - K * pp / b)) = 0 ↔
      (n1 / n - a0 * K * pp / (a0 - K * pp / b)) = 0 := by
    rw [mul_eq_zero]
    simp [hcoef]
  rw [hsplit]

/-! ## 6. Witnesses (non-vacuity) -/

/-- the witness lapse N(r) = 2 - 1/(r+1). -/
def Nw3 (r : ℝ) : ℝ := 2 - 1 / (r + 1)
/-- the witness radial function B(r) = 1 + 1/(r+1). -/
def Bw3 (r : ℝ) : ℝ := 1 + 1 / (r + 1)
/-- the witness areal radius R(r) = r B(r). -/
def Rw3 (r : ℝ) : ℝ := r * (1 + 1 / (r + 1))

theorem witness_S3Data : S3Data (Set.Ioi 0) Nw3 Bw3 Rw3 := by
  refine ⟨isOpen_Ioi, fun r hr => hr, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro r hr
    have h : r + 1 ≠ 0 := by have : (0:ℝ) < r := hr; linarith
    refine ContDiffAt.contDiffWithinAt ?_
    unfold Nw3; fun_prop (disch := assumption)
  · intro r hr
    have h : r + 1 ≠ 0 := by have : (0:ℝ) < r := hr; linarith
    refine ContDiffAt.contDiffWithinAt ?_
    unfold Bw3; fun_prop (disch := assumption)
  · intro r hr
    have h : r + 1 ≠ 0 := by have : (0:ℝ) < r := hr; linarith
    refine ContDiffAt.contDiffWithinAt ?_
    unfold Rw3; fun_prop (disch := assumption)
  · intro r hr
    have hr' : (0:ℝ) < r := hr
    have h1 : (0:ℝ) < r + 1 := by linarith
    have h2 : 1 / (r + 1) < 2 := by rw [div_lt_iff₀ h1]; linarith
    unfold Nw3; linarith
  · intro r hr
    have hr' : (0:ℝ) < r := hr
    have h1 : (0:ℝ) < r + 1 := by linarith
    unfold Bw3
    have h2 : (0:ℝ) < 1 / (r + 1) := by positivity
    linarith
  · intro r hr
    have hr' : (0:ℝ) < r := hr
    have h1 : (0:ℝ) < r + 1 := by linarith
    unfold Rw3
    have h2 : (0:ℝ) < 1 + 1 / (r + 1) := by positivity
    exact mul_pos hr' h2

/-- the witness configuration's values at r = 7/5 (exact rationals; K = 1/2, Lambda = 1/10, mu = 3/2,
W(K p / B) = 2/3 and W' = 7/5 are the witness values of the abstract W and W', not a law). -/
theorem EN_ne_zero :
    EN (1 / 10) (3 / 2) (1 / 2) (2 / 3) (7 / 5) (7 / 5) (19 / 12) (25 / 144) (-125 / 864) (17 / 12)
      (-25 / 144) (125 / 864) (119 / 60) (169 / 144) (-125 / 864) (6 / 25) (1 / 10)
      = 40775932589 / 15907104000 := by
  simp only [EN]
  norm_num

theorem EN_ne_zero' :
    EN (1 / 10) (3 / 2) (1 / 2) (2 / 3) (7 / 5) (7 / 5) (19 / 12) (25 / 144) (-125 / 864) (17 / 12)
      (-25 / 144) (125 / 864) (119 / 60) (169 / 144) (-125 / 864) (6 / 25) (1 / 10) ≠ 0 := by
  rw [EN_ne_zero]
  norm_num

theorem Ep_ne_zero :
    Ep (1 / 10) (3 / 2) (1 / 2) (2 / 3) (7 / 5) (7 / 5) (19 / 12) (25 / 144) (-125 / 864) (17 / 12)
      (-25 / 144) (125 / 864) (119 / 60) (169 / 144) (-125 / 864) (6 / 25) (1 / 10)
      = -1675163 / 432000 := by
  simp only [Ep]
  norm_num

theorem Ep_ne_zero' :
    Ep (1 / 10) (3 / 2) (1 / 2) (2 / 3) (7 / 5) (7 / 5) (19 / 12) (25 / 144) (-125 / 864) (17 / 12)
      (-25 / 144) (125 / 864) (119 / 60) (169 / 144) (-125 / 864) (6 / 25) (1 / 10) ≠ 0 := by
  rw [Ep_ne_zero]
  norm_num

/-- every variation class has a non-zero member: an explicit bump with compact support inside an open set. -/
theorem witness_bump (r0 : ℝ) {U : Set ℝ} (hU : IsOpen U) (hr0 : r0 ∈ U) :
    ∃ f : ℝ → ℝ, ContDiff ℝ ∞ f ∧ tsupport f ⊆ U ∧ f r0 ≠ 0 := by
  obtain ⟨f, hfs, hfc, hfd, hfr, hf1⟩ := exists_contDiff_tsupport_subset (n := ⊤) (hU.mem_nhds hr0)
  exact ⟨f, hfd, hfs, by rw [hf1]; norm_num⟩

end QW4SP
end
