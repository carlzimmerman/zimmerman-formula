import Mathlib
/-!
H2N2 (criteria frozen 87be9cbf08): G8b (H2) step 2, the algebraic core of the lower bound on the gradient operator.

DERIVATION.md: V = A_H^-1 - K L^-1 + G with G = gamma_L Theta >= 0 a multiplication operator. After the elimination
(D1) and the operator steps (D3: A_H <= L/K from H >= K, then inverse monotonicity) the gradient form is
  <u, V u> = m Q + sum_i G_i u_i^2,   m Q = <u, (A_H^-1 - K L^-1) u> >= 0,
on any finite discretisation or pointwise integrand. Lean certifies, under the stated hypotheses:
  T1  m >= 0, Q >= 0, G_i >= c for all i  ==>  c * sum u_i^2 <= m Q + sum G_i u_i^2          (plain norm)
  T2  same                                ==>  1 * sum G_i u_i^2 <= m Q + sum G_i u_i^2       (Theta-weighted norm)
  T3  Fourier symbol: K > 0, h_i >= K, xi != 0, G >= c  ==>  c <= G + 1/qH - K/k^2
  T4  P9 gradient part: monotone in G and positive; and 1/chi9 >= G K/(K + G mu^2)
  T5  omega^2 = a/b > 0 from a >= c b0, c > 0, b0 > 0, b > 0
  exact-rational instances at the outer edge of B4 and B5 on each footing, and a wrong-sign counter-instance.
It does NOT certify: the elimination and integration step (Woodbury, boundary terms), operator monotonicity of the
inverse, the compactness / Weyl sharpness argument, f'' >= 0 on pieces 2-4 of the blend (H2N1's exact Sturm counts),
or that I4 / I5 hold on the backgrounds (numerical routes). No `sorry`, no `axiom`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/

namespace H2N2

open Finset

/-- T1: the pointwise / finite-sum integrand of the gradient form is bounded below by c times the plain square. -/
theorem T1_plain {ι : Type*} (s : Finset ι) (m Q c : ℝ) (G u : ι → ℝ)
    (hm : 0 ≤ m) (hQ : 0 ≤ Q) (hG : ∀ i ∈ s, c ≤ G i) :
    c * ∑ i ∈ s, u i ^ 2 ≤ m * Q + ∑ i ∈ s, G i * u i ^ 2 := by
  have h1 : c * ∑ i ∈ s, u i ^ 2 = ∑ i ∈ s, c * u i ^ 2 := by rw [Finset.mul_sum]
  have h2 : ∑ i ∈ s, c * u i ^ 2 ≤ ∑ i ∈ s, G i * u i ^ 2 :=
    Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (hG i hi) (sq_nonneg (u i)))
  have h3 : 0 ≤ m * Q := mul_nonneg hm hQ
  linarith

/-- T2: in the Theta-weighted norm sum G_i u_i^2 the constant is exactly 1. -/
theorem T2_weighted {ι : Type*} (s : Finset ι) (m Q : ℝ) (G u : ι → ℝ)
    (hm : 0 ≤ m) (hQ : 0 ≤ Q) :
    1 * ∑ i ∈ s, G i * u i ^ 2 ≤ m * Q + ∑ i ∈ s, G i * u i ^ 2 := by
  have h3 : 0 ≤ m * Q := mul_nonneg hm hQ
  linarith

/-- The weighted norm dominates c times the plain norm (G_i ≥ c), so T2 implies T1 at m Q = 0 too. -/
theorem T2_to_T1 {ι : Type*} (s : Finset ι) (c : ℝ) (G u : ι → ℝ) (hG : ∀ i ∈ s, c ≤ G i) :
    c * ∑ i ∈ s, u i ^ 2 ≤ ∑ i ∈ s, G i * u i ^ 2 := by
  have := T1_plain s 0 0 c G u le_rfl le_rfl hG
  simpa using this

/-- qH = xi.H^-1.xi for H = diag(h1, h2, h3) in its own frame; k2 = |xi|^2. -/
noncomputable def qH (h1 h2 h3 x1 x2 x3 : ℝ) : ℝ := x1 ^ 2 / h1 + x2 ^ 2 / h2 + x3 ^ 2 / h3
def k2 (x1 x2 x3 : ℝ) : ℝ := x1 ^ 2 + x2 ^ 2 + x3 ^ 2

/-- The Fourier symbol of V at mu = 0: G + 1/qH - K/k^2 (DERIVATION D4a). -/
noncomputable def Vsym (K G q k : ℝ) : ℝ := G + 1 / q - K / k

theorem qH_pos (h1 h2 h3 x1 x2 x3 : ℝ) (h1p : 0 < h1) (h2p : 0 < h2) (h3p : 0 < h3)
    (hx : 0 < k2 x1 x2 x3) : 0 < qH h1 h2 h3 x1 x2 x3 := by
  unfold qH; unfold k2 at hx
  have a1 : x1 ^ 2 / h1 * h1 = x1 ^ 2 := div_mul_cancel₀ _ h1p.ne'
  have a2 : x2 ^ 2 / h2 * h2 = x2 ^ 2 := div_mul_cancel₀ _ h2p.ne'
  have a3 : x3 ^ 2 / h3 * h3 = x3 ^ 2 := div_mul_cancel₀ _ h3p.ne'
  have b1 : 0 ≤ x1 ^ 2 / h1 := div_nonneg (sq_nonneg _) h1p.le
  have b2 : 0 ≤ x2 ^ 2 / h2 := div_nonneg (sq_nonneg _) h2p.le
  have b3 : 0 ≤ x3 ^ 2 / h3 := div_nonneg (sq_nonneg _) h3p.le
  by_contra hc0
  have hc := not_lt.mp hc0
  have z1 : x1 ^ 2 / h1 = 0 := by linarith
  have z2 : x2 ^ 2 / h2 = 0 := by linarith
  have z3 : x3 ^ 2 / h3 = 0 := by linarith
  rw [z1] at a1; rw [z2] at a2; rw [z3] at a3
  linarith

/-- Lemma (D4b): K qH ≤ k^2 when h_i ≥ K > 0. -/
theorem K_qH_le_k2 (K h1 h2 h3 x1 x2 x3 : ℝ) (hK : 0 < K) (h1K : K ≤ h1) (h2K : K ≤ h2) (h3K : K ≤ h3) :
    K * qH h1 h2 h3 x1 x2 x3 ≤ k2 x1 x2 x3 := by
  unfold qH k2
  have h1p : 0 < h1 := lt_of_lt_of_le hK h1K
  have h2p : 0 < h2 := lt_of_lt_of_le hK h2K
  have h3p : 0 < h3 := lt_of_lt_of_le hK h3K
  have e1 : K * (x1 ^ 2 / h1) ≤ x1 ^ 2 := by
    rw [mul_div_assoc', div_le_iff₀ h1p]; nlinarith [sq_nonneg x1]
  have e2 : K * (x2 ^ 2 / h2) ≤ x2 ^ 2 := by
    rw [mul_div_assoc', div_le_iff₀ h2p]; nlinarith [sq_nonneg x2]
  have e3 : K * (x3 ^ 2 / h3) ≤ x3 ^ 2 := by
    rw [mul_div_assoc', div_le_iff₀ h3p]; nlinarith [sq_nonneg x3]
  nlinarith

/-- T3 (core, scalar form): q > 0, k > 0, K q ≤ k, G ≥ c  ==>  c ≤ G + 1/q - K/k. -/
theorem T3_core (K G c q k : ℝ) (hq : 0 < q) (hk : 0 < k) (hKq : K * q ≤ k) (hGc : c ≤ G) :
    c ≤ Vsym K G q k := by
  unfold Vsym
  have e : 1 / q - K / k = (k - K * q) / (q * k) := by field_simp
  have : 0 ≤ (k - K * q) / (q * k) := div_nonneg (by linarith) (mul_pos hq hk).le
  linarith

/-- T3 on the symbol, every direction xi ≠ 0, H = diag(h_i) with h_i ≥ K. -/
theorem T3_symbol (K G c h1 h2 h3 x1 x2 x3 : ℝ) (hK : 0 < K)
    (h1K : K ≤ h1) (h2K : K ≤ h2) (h3K : K ≤ h3) (hx : 0 < k2 x1 x2 x3) (hGc : c ≤ G) :
    c ≤ Vsym K G (qH h1 h2 h3 x1 x2 x3) (k2 x1 x2 x3) :=
  T3_core K G c _ _
    (qH_pos h1 h2 h3 x1 x2 x3 (lt_of_lt_of_le hK h1K) (lt_of_lt_of_le hK h2K) (lt_of_lt_of_le hK h3K) hx) hx
    (K_qH_le_k2 K h1 h2 h3 x1 x2 x3 hK h1K h2K h3K) hGc

/-- T4a: the P9 gradient multiplier G K/(K + G mu^2) is positive and increasing in G. -/
theorem T4a_p9_monotone (K G g0 nu : ℝ) (hK : 0 < K) (hg0 : 0 < g0) (hG : g0 ≤ G) (hnu : 0 ≤ nu) :
    0 < g0 * K / (K + g0 * nu) ∧ g0 * K / (K + g0 * nu) ≤ G * K / (K + G * nu) := by
  have d0 : 0 < K + g0 * nu := by nlinarith [mul_nonneg hg0.le hnu]
  have d1 : 0 < K + G * nu := by nlinarith [mul_nonneg (le_trans hg0.le hG) hnu]
  refine ⟨by positivity, ?_⟩
  rw [div_le_div_iff₀ d0 d1]
  nlinarith [mul_nonneg (mul_nonneg hK.le hK.le) (sub_nonneg.mpr hG)]

/-- T4b: 1/chi9 ≥ G K/(K + G mu^2), chi9 = q/(1 + G q) + mu^2/K (DERIVATION D5). -/
theorem T4b_chi9 (K G q nu : ℝ) (hK : 0 < K) (hG : 0 < G) (hq : 0 < q) (hnu : 0 ≤ nu) :
    G * K / (K + G * nu) ≤ 1 / (q / (1 + G * q) + nu / K) := by
  have h1 : 0 < 1 + G * q := by nlinarith [mul_pos hG hq]
  have hc : 0 < q / (1 + G * q) + nu / K := by
    have : 0 < q / (1 + G * q) := div_pos hq h1
    have : 0 ≤ nu / K := div_nonneg hnu hK.le
    linarith
  have d1 : 0 < K + G * nu := by nlinarith [mul_nonneg hG.le hnu]
  rw [div_le_div_iff₀ d1 hc]
  have e : q / (1 + G * q) + nu / K = (q * K + nu * (1 + G * q)) / ((1 + G * q) * K) := by
    field_simp
  rw [e, mul_div_assoc', div_le_iff₀ (mul_pos h1 hK)]
  nlinarith [mul_pos hG hK, mul_nonneg hG.le hnu, mul_pos hq hK]

/-- T5: omega^2 = a / b > 0 when a ≥ c b0 with c, b0, b > 0 (Rayleigh quotient of V over A^-1). -/
theorem T5_omega2 (a b b0 c : ℝ) (hc : 0 < c) (hb0 : 0 < b0) (hb : 0 < b) (ha : c * b0 ≤ a) : 0 < a / b := by
  have : 0 < a := lt_of_lt_of_le (mul_pos hc hb0) ha
  positivity

/-- Counter-instance (TW-S read algebraically): a wrong-sign stiffness G = -1 with K = qH = k^2 = 1 gives a negative
gradient symbol, so no positive lower bound exists. -/
theorem TW_wrong_sign : Vsym 1 (-1) 1 1 < 0 := by
  unfold Vsym; norm_num

/-- Counter-instance to M1 (hypothesis G_i ≥ c dropped): one index, G = 0, c = 1, u = 1, m Q = 0 gives 1 > 0. -/
theorem M1_counter : ¬ ((1 : ℝ) * ∑ _i ∈ ({()} : Finset Unit), (1 : ℝ) ^ 2 ≤ 0 * 0 + ∑ _i ∈ ({()} : Finset Unit), (0 : ℝ) * 1 ^ 2) := by
  simp

/-- Counter-instance to M2 (I4 dropped): h1 = 1/2 < K = 1, xi = (1, 0, 0), so qH = 2, k^2 = 1; G = c = 1/1000:
the symbol is 1/1000 + 1/2 - 1 < c. -/
theorem M2_counter : Vsym 1 (1 / 1000) 2 1 < 1 / 1000 := by
  unfold Vsym; norm_num

/-! ## Exact-rational instances at the outer edge of the graded domain (the worst graded point of (C-2)) -/

/-- First piece of the blend: f'' = A q^4, A = 734183424/8922115 (H2N1 S4); c = gamma_L A q^4 with gamma_L = 1/2. -/
noncomputable def cEdge (q : ℝ) : ℝ := (1 / 2 : ℝ) * (734183424 / 8922115 : ℝ) * q ^ 4

theorem cEdge_mono (q q' : ℝ) (h0 : 0 ≤ q') (h : q' ≤ q) : cEdge q' ≤ cEdge q := by
  unfold cEdge
  have : q' ^ 4 ≤ q ^ 4 := pow_le_pow_left₀ h0 h 4
  nlinarith

/-- B4 canonical: outer edge q = 0.0005073903246 >= q_lo = 5073/10000000; c = gamma_L A q^4 >= 681/250000000000000 (lane value 2.72694e-12). -/
theorem inst_B4_canonical : ((681 : ℝ) / 250000000000000) ≤ cEdge ((5073 : ℝ) / 10000000) ∧ (0 : ℝ) < (681 : ℝ) / 250000000000000 := by
  unfold cEdge; constructor <;> norm_num

/-- T1 at the B4 canonical edge: any discretisation with G_i >= gamma_L A q_lo^4 has the plain-norm bound with c_rat. -/
theorem inst_B4_canonical_T1 {ι : Type*} (s : Finset ι) (m Q : ℝ) (G u : ι → ℝ) (hm : 0 ≤ m) (hQ : 0 ≤ Q)
    (hG : ∀ i ∈ s, cEdge ((5073 : ℝ) / 10000000) ≤ G i) :
    ((681 : ℝ) / 250000000000000) * ∑ i ∈ s, u i ^ 2 ≤ m * Q + ∑ i ∈ s, G i * u i ^ 2 :=
  T1_plain s m Q _ G u hm hQ (fun i hi => le_trans inst_B4_canonical.1 (hG i hi))

/-- B5 canonical: outer edge q = 0.01134559235 >= q_lo = 567/50000; c = gamma_L A q^4 >= 6803/10000000000 (lane value 6.81735e-07). -/
theorem inst_B5_canonical : ((6803 : ℝ) / 10000000000) ≤ cEdge ((567 : ℝ) / 50000) ∧ (0 : ℝ) < (6803 : ℝ) / 10000000000 := by
  unfold cEdge; constructor <;> norm_num

/-- T1 at the B5 canonical edge: any discretisation with G_i >= gamma_L A q_lo^4 has the plain-norm bound with c_rat. -/
theorem inst_B5_canonical_T1 {ι : Type*} (s : Finset ι) (m Q : ℝ) (G u : ι → ℝ) (hm : 0 ≤ m) (hQ : 0 ≤ Q)
    (hG : ∀ i ∈ s, cEdge ((567 : ℝ) / 50000) ≤ G i) :
    ((6803 : ℝ) / 10000000000) * ∑ i ∈ s, u i ^ 2 ≤ m * Q + ∑ i ∈ s, G i * u i ^ 2 :=
  T1_plain s m Q _ G u hm hQ (fun i hi => le_trans inst_B5_canonical.1 (hG i hi))

/-- B4 alt: outer edge q = 0.0003429384986 >= q_lo = 3429/10000000; c = gamma_L A q^4 >= 711/1250000000000000 (lane value 5.69078e-13). -/
theorem inst_B4_alt : ((711 : ℝ) / 1250000000000000) ≤ cEdge ((3429 : ℝ) / 10000000) ∧ (0 : ℝ) < (711 : ℝ) / 1250000000000000 := by
  unfold cEdge; constructor <;> norm_num

/-- T1 at the B4 alt edge: any discretisation with G_i >= gamma_L A q_lo^4 has the plain-norm bound with c_rat. -/
theorem inst_B4_alt_T1 {ι : Type*} (s : Finset ι) (m Q : ℝ) (G u : ι → ℝ) (hm : 0 ≤ m) (hQ : 0 ≤ Q)
    (hG : ∀ i ∈ s, cEdge ((3429 : ℝ) / 10000000) ≤ G i) :
    ((711 : ℝ) / 1250000000000000) * ∑ i ∈ s, u i ^ 2 ≤ m * Q + ∑ i ∈ s, G i * u i ^ 2 :=
  T1_plain s m Q _ G u hm hQ (fun i hi => le_trans inst_B4_alt.1 (hG i hi))

/-- B5 alt: outer edge q = 0.007668337837 >= q_lo = 1917/250000; c = gamma_L A q^4 >= 711/5000000000 (lane value 1.42269e-07). -/
theorem inst_B5_alt : ((711 : ℝ) / 5000000000) ≤ cEdge ((1917 : ℝ) / 250000) ∧ (0 : ℝ) < (711 : ℝ) / 5000000000 := by
  unfold cEdge; constructor <;> norm_num

/-- T1 at the B5 alt edge: any discretisation with G_i >= gamma_L A q_lo^4 has the plain-norm bound with c_rat. -/
theorem inst_B5_alt_T1 {ι : Type*} (s : Finset ι) (m Q : ℝ) (G u : ι → ℝ) (hm : 0 ≤ m) (hQ : 0 ≤ Q)
    (hG : ∀ i ∈ s, cEdge ((1917 : ℝ) / 250000) ≤ G i) :
    ((711 : ℝ) / 5000000000) * ∑ i ∈ s, u i ^ 2 ≤ m * Q + ∑ i ∈ s, G i * u i ^ 2 :=
  T1_plain s m Q _ G u hm hQ (fun i hi => le_trans inst_B5_alt.1 (hG i hi))


end H2N2
