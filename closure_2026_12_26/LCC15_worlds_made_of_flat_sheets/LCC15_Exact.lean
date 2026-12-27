import LCC15_Both
/-! THE EXACT IDENTITY between two slices with the same moving data: energy against the difference of the clocks' rates, clock against the difference of the shapes. Nothing is left out here. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
/-! ### at one place -/
/-- the leading part; the part of unequal growth; the push's part, both never below zero -/
noncomputable def pL (G r b N1 β β' κ c1 ν Y1 H1 : ℝ) : ℝ := 4 * (b * N1 / r * β' ^ 2) + r * b ^ 3 * β ^ 2 * (-8 * κ * N1 - 64 * Real.pi * G * N1 * H1 + 6 * c1 - 144 * Real.pi * G * ν * Y1)
noncomputable def pQ (r b L N1 N2 β Q : ℝ) : ℝ := 6 * r * Q ^ 2 / b ^ 3 * (N2 / L ^ 3 * (L ^ 4 - 1 - 4 * β) + N1 * (1 / L ^ 4 - 1 + 4 * β))
noncomputable def pC (G r b L N1 N2 W1 W2 g1 g2 p1 p2 : ℝ) : ℝ := 16 * Real.pi * G * (r * b ^ 3) * (N2 * L * (W1 - W2 - g2 * (p1 - p2)) + N1 * L ^ 2 * (W2 - W1 - g1 * (p2 - p1)))
/-- what is small beside squares -/
noncomputable def pR (G r b L N1 N2 β β' κ c1 ν Y1 Y2 H1 H2 : ℝ) : ℝ :=
  2 * ((b * L * N2 - b * N1) / r) * β' ^ 2
    - 2 * κ * (r * b ^ 3) * (L ^ 3 * N2 * (1 / L ^ 2 - 1 + 2 * β - 2 * β ^ 2) + (L ^ 3 * N2 - N1) * (2 * β ^ 2) + N1 * (L ^ 2 - 1 - 2 * β - 2 * β ^ 2))
    - 16 * Real.pi * G * (r * b ^ 3) * (L ^ 3 * N2 * H2 * (1 / L ^ 2 - 1 + 2 * β - 2 * β ^ 2) + (L ^ 3 * N2 * H2 - N1 * H1) * (2 * β ^ 2) + N1 * H1 * (L ^ 2 - 1 - 2 * β - 2 * β ^ 2))
    + 2 * c1 * (r * b ^ 3) * (β * (L ^ 3 - 1 - 3 * β))
    - 16 * Real.pi * G * ν * (r * b ^ 3) * (L ^ 3 * Y2 * (1 / L ^ 3 - 1 + 3 * β - 9 / 2 * β ^ 2) + (L ^ 3 * Y2 - Y1) * (9 / 2 * β ^ 2) + Y1 * (L ^ 3 - 1 - 3 * β - 9 / 2 * β ^ 2))
/-- the identity at one place -/
lemma alg (G : ℝ) {r b L : ℝ} (N1 N2 n1 n2 B β β' Q κ W1 W2 g1 g2 P1 P2 c1 c2 ν Y1 Y2 S : ℝ) (hr : r ≠ 0) (hb : b ≠ 0) (hL : L ≠ 0) :
    pL G r b N1 β β' κ c1 ν Y1 (g1 * (P1 / b ^ 2) - W1) + pQ r b L N1 N2 β Q + pC G r b L N1 N2 W1 W2 g1 g2 (P1 / b ^ 2) (P2 / (b * L) ^ 2)
      + pR G r b L N1 N2 β β' κ c1 ν Y1 Y2 (g1 * (P1 / b ^ 2) - W1) (g2 * (P2 / (b * L) ^ 2) - W2) + 2 * (c2 - c1) * (β * (r * (b * L) ^ 3))
      - 16 * Real.pi * G * ((P2 - P1) * S + ν * ((r * (b * L) ^ 3 - r * b ^ 3) * (Y2 - Y1))) - 16 * Real.pi * G * ((P2 - P1) * (N2 * r * (b * L) * g2 - N1 * r * b * g1 - S))
    = (b * L / r * (4 * (n2 - (n1 * (1 / L) + N1 * (1 / L * -β'))) * (B + β') + 2 * (N2 - N1 * (1 / L)) * (B + β') ^ 2)
          - r * (N2 - N1 * (1 / L)) * (6 * Q ^ 2 / (b * L) ^ 3 - 2 * κ * (b * L) ^ 3 + 16 * Real.pi * G * (b * L) ^ 3 * W2))
        + (-2 * (b * L / r * n2 * (2 * β')) - r * (b * L) ^ 3 * (2 * β) * (2 * N2 * (κ + 6 * Q ^ 2 / (b * L) ^ 6) - c2 + 24 * Real.pi * G * ν * Y2 + 16 * Real.pi * G * N2 * (g2 * (P2 / (b * L) ^ 2) - W2)))
        - (b / r * (4 * ((n2 * L + N2 * (L * β')) - n1) * B + 2 * (N2 * L - N1) * B ^ 2)
          - r * (N2 * L - N1) * (6 * Q ^ 2 / b ^ 3 - 2 * κ * b ^ 3 + 16 * Real.pi * G * b ^ 3 * W1))
        - (-2 * (b / r * n1 * (2 * β')) - r * b ^ 3 * (2 * β) * (2 * N1 * (κ + 6 * Q ^ 2 / b ^ 6) - c1 + 24 * Real.pi * G * ν * Y1 + 16 * Real.pi * G * N1 * (g1 * (P1 / b ^ 2) - W1))) := by
  unfold pL pQ pC pR; field_simp; ring
/-- a bit's energy when the shape changes: it lies above the tangent -/
lemma bit_up {z β : ℝ} (hz : 0 ≤ z) : √(1 + z) - β * (2 * √(1 + z) - 1 / √(1 + z)) ≤ Real.exp (-β) * √(1 + z * Real.exp (-β) ^ 2) := by
  set a := Real.exp (-β) with ha
  have a0 : 0 < a := Real.exp_pos _
  have h1 : 1 - β ≤ a := by have := Real.add_one_le_exp (-β); linarith
  have h2 : 1 - 2 * β ≤ a ^ 2 := by
    have := Real.add_one_le_exp (-2 * β)
    have e : Real.exp (-2 * β) = a ^ 2 := by rw [ha, ← Real.exp_nat_mul]; congr 1; push_cast; ring
    rw [e] at this; linarith
  have S0 : 0 < √(1 + z) := Real.sqrt_pos.2 (by linarith)
  have S2 : √(1 + z) ^ 2 = 1 + z := Real.sq_sqrt (by linarith)
  have R0 : 0 ≤ √(1 + z * a ^ 2) := Real.sqrt_nonneg _
  have R2 : √(1 + z * a ^ 2) ^ 2 = 1 + z * a ^ 2 := Real.sq_sqrt (by positivity)
  have k : a + z * a ^ 2 ≤ a * √(1 + z * a ^ 2) * √(1 + z) := by
    refine le_of_sq_le_sq ?_ (by positivity)
    have : (a * √(1 + z * a ^ 2) * √(1 + z)) ^ 2 = a ^ 2 * (1 + z * a ^ 2) * (1 + z) := by rw [mul_pow, mul_pow, S2, R2]
    rw [this]
    have := mul_nonneg hz (sq_nonneg (a - a ^ 2))
    nlinarith
  have m : (√(1 + z) - β * (2 * √(1 + z) - 1 / √(1 + z))) * √(1 + z) ≤ a * √(1 + z * a ^ 2) * √(1 + z) := by
    have e : (√(1 + z) - β * (2 * √(1 + z) - 1 / √(1 + z))) * √(1 + z) = √(1 + z) ^ 2 - β * (2 * √(1 + z) ^ 2 - 1) := by field_simp
    rw [e, S2]
    have := mul_le_mul_of_nonneg_left h2 hz
    nlinarith
  exact le_of_mul_le_mul_right m S0
/-- a bit's part of the identity is never below zero -/
lemma bit_part {b L w β M1 M2 : ℝ} (hb : 0 < b) (hL : L = Real.exp β) (h1 : 0 ≤ M1) (h2 : 0 ≤ M2) :
    2 * (√(1 + w ^ 2 / (b * L) ^ 2) * (M2 - M1 * (1 / L))) + (2 * √(1 + w ^ 2 / (b * L) ^ 2) - 1 / √(1 + w ^ 2 / (b * L) ^ 2)) * M2 * (2 * β)
      ≤ 2 * (√(1 + w ^ 2 / b ^ 2) * (M2 * L - M1)) + (2 * √(1 + w ^ 2 / b ^ 2) - 1 / √(1 + w ^ 2 / b ^ 2)) * M1 * (2 * β) := by
  have L0 : 0 < L := by rw [hL]; exact Real.exp_pos _
  have a := bit_up (z := w ^ 2 / b ^ 2) (β := β) (by positivity)
  have c := bit_up (z := w ^ 2 / (b * L) ^ 2) (β := -β) (by positivity)
  rw [neg_neg, ← hL] at c
  rw [Real.exp_neg, ← hL] at a
  have e1 : w ^ 2 / b ^ 2 * L⁻¹ ^ 2 = w ^ 2 / (b * L) ^ 2 := by field_simp
  have e2 : w ^ 2 / (b * L) ^ 2 * L ^ 2 = w ^ 2 / b ^ 2 := by field_simp
  rw [e1] at a; rw [e2] at c
  have a' := mul_le_mul_of_nonneg_left a h1
  have c' := mul_le_mul_of_nonneg_left c h2
  rw [one_div L]
  linarith
/-- eight sums in one -/
lemma Rd8 {A : ℝ} {f1 f2 f3 f4 f5 f6 f7 f8 : ℝ → ℝ} (c1 : Continuous f1) (c2 : Continuous f2) (c3 : Continuous f3) (c4 : Continuous f4) (c5 : Continuous f5) (c6 : Continuous f6) (c7 : Continuous f7) (c8 : Continuous f8) :
    Rd A (fun x => (f1 x - f2 x) + (-2 * f3 x - f4 x) - (f5 x - f6 x) - (-2 * f7 x - f8 x)) = (Rd A f1 - Rd A f2) + (-2 * Rd A f3 - Rd A f4) - (Rd A f5 - Rd A f6) - (-2 * Rd A f7 - Rd A f8) := by
  rw [Rd_sub (by fun_prop) (by fun_prop), Rd_sub (by fun_prop) (by fun_prop), Rd_add (by fun_prop) (by fun_prop), Rd_sub c1 c2, Rd_sub (by fun_prop) c4, Rd_sub c5 c6, Rd_sub (by fun_prop) c8, Rd_mul, Rd_mul]
lemma two_le {A : ℝ} (hA : 0 ≤ A) {f1 f2 g1 g2 : ℝ → ℝ} (c1 : Continuous f1) (c2 : Continuous f2) (d1 : Continuous g1) (d2 : Continuous g2) (h : ∀ q, 2 * f1 q + f2 q ≤ 2 * g1 q + g2 q) : 2 * Rd A f1 + Rd A f2 ≤ 2 * Rd A g1 + Rd A g2 := by
  rw [← Rd_mul, ← Rd_mul, ← Rd_add (by fun_prop) c2, ← Rd_add (by fun_prop) d2]; exact Rd_mono hA (by fun_prop) (by fun_prop) h
namespace Fm
variable {ι : Type*} {k : ℕ}
/-- the ratio b2/b1 -/
noncomputable def L (F1 F2 : Fm ι k) (i : ι) (x : ℝ) : ℝ := Real.exp (be F1 F2 i x)
/-- all of the identity but the matter -/
noncomputable def dens (c : Par) (F1 F2 : Fm ι k) (i : ι) (x : ℝ) : ℝ :=
  pL c.G (F1.r i x) (F1.b i x) (F1.N i x) (be F1 F2 i x) (be' F1 F2 i x) (F1.ka i) (F1.c1 i) (F1.nu i) (F1.Y i x) ((low c F1 F2).H c i x) + pQ (F1.r i x) (F1.b i x) (L F1 F2 i x) (F1.N i x) (F2.N i x) (be F1 F2 i x) (F1.Q i x)
    + pC c.G (F1.r i x) (F1.b i x) (L F1 F2 i x) (F1.N i x) (F2.N i x) ((low c F1 F2).W c i x) ((mid c F1 F2).W c i x) ((low c F1 F2).g c i x) ((mid c F1 F2).g c i x) ((low c F1 F2).p i x) ((mid c F1 F2).p i x)
    + pR c.G (F1.r i x) (F1.b i x) (L F1 F2 i x) (F1.N i x) (F2.N i x) (be F1 F2 i x) (be' F1 F2 i x) (F1.ka i) (F1.c1 i) (F1.nu i) (F1.Y i x) (F2.Y i x) ((low c F1 F2).H c i x) ((mid c F1 F2).H c i x)
    + 2 * (F2.c1 i - F1.c1 i) * (be F1 F2 i x * (mid c F1 F2).v i x)
    - 16 * Real.pi * c.G * (((mid c F1 F2).P i x - (low c F1 F2).P i x) * dY' c F1 F2 i x + F1.nu i * (((mid c F1 F2).v i x - F1.v i x) * dY F1 F2 i x))
    - 16 * Real.pi * c.G * (((mid c F1 F2).P i x - (low c F1 F2).P i x) * (F2.N i x * F1.r i x * F2.b i x * (mid c F1 F2).g c i x - F1.N i x * F1.r i x * F1.b i x * (low c F1 F2).g c i x - dY' c F1 F2 i x))
lemma bL (F1 F2 : Fm ι k) (i : ι) (x : ℝ) : F2.b i x = F1.b i x * L F1 F2 i x := by unfold b L be; rw [← Real.exp_add]; congr 1; ring
namespace Duo
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
lemma t2 (i : ι) : Tst A (fun x => F2.N i x - F1.N i x * (1 / L F1 F2 i x)) fun x => F2.N' i x - (F1.N' i x * (1 / L F1 F2 i x) + F1.N i x * (1 / L F1 F2 i x * -be' F1 F2 i x)) := by
  have a := (D.tbe i).neg.exp
  have e : ∀ x, Real.exp (-be F1 F2 i x) = 1 / L F1 F2 i x := fun x => by unfold L; rw [Real.exp_neg, one_div]
  simp only [e] at a
  exact (D.E2.tN i).sub ((D.E1.tN i).mul a)
lemma t1 (i : ι) : Tst A (fun x => F2.N i x * L F1 F2 i x - F1.N i x) fun x => F2.N' i x * L F1 F2 i x + F2.N i x * (L F1 F2 i x * be' F1 F2 i x) - F1.N' i x := ((D.E2.tN i).mul (D.tbe i).exp).sub (D.E1.tN i)
/-- THE IDENTITY, matter left out: at most what the second's two defects read -/
theorem key (i : ι) : Rd A (dens c F1 F2 i) ≤ (mid c F1 F2).en A c m i (fun x => F2.N i x - F1.N i x * (1 / L F1 F2 i x)) (fun x => F2.N' i x - (F1.N' i x * (1 / L F1 F2 i x) + F1.N i x * (1 / L F1 F2 i x * -be' F1 F2 i x)))
    + (mid c F1 F2).cl A c m i (fun x => 2 * be F1 F2 i x) fun x => 2 * be' F1 F2 i x := by
  have hA := D.hA.le
  have z1 := D.en_low i (D.t1 i); have z2 := D.cl_low i ((D.tbe i).smul 2)
  have cm := D.cmid; have clw := D.clow
  have cL : Continuous (L F1 F2 i) := (D.tbe i).cont.rexp
  have L0 : ∀ x, L F1 F2 i x ≠ 0 := fun x => (Real.exp_pos _).ne'
  have cL' : Continuous fun x => 1 / L F1 F2 i x := continuous_const.div₀ cL L0
  have cb := (D.tbe i).cont; have cb' := (D.tbe i).c
  have cT2 := (D.t2 i).cont; have cT2' := (D.t2 i).c; have cT1 := (D.t1 i).cont; have cT1' := (D.t1 i).c
  have ce : ∀ {F : Fm ι k}, F.Cts → ∀ {φ φ' : ℝ → ℝ}, Continuous φ → Continuous φ' → Continuous (fun x => F.b i x / F.r i x * (4 * φ' x * F.B' i x + 2 * φ x * F.B' i x ^ 2))
      ∧ Continuous (fun x => F.r i x * φ x * (6 * F.Q i x ^ 2 / F.b i x ^ 3 - 2 * F.ka i * F.b i x ^ 3 + 16 * Real.pi * c.G * F.b i x ^ 3 * F.W c i x))
      ∧ Continuous (fun x => F.b i x / F.r i x * F.N' i x * φ' x)
      ∧ Continuous (fun x => F.v i x * φ x * (2 * F.N i x * (F.ka i + 6 * F.Q i x ^ 2 / F.b i x ^ 6) - F.c1 i + 24 * Real.pi * c.G * F.nu i * F.Y i x + 16 * Real.pi * c.G * F.N i x * F.H c i x)) := fun {F} cF {φ φ'} c1 c2 => by
    have a1 := cF.br i; have a2 := cF.B' i; have a3 := cF.r i; have a4 := cF.Q i; have a5 := cF.b i; have a6 := cF.W c i; have a7 := cF.H c i; have a8 := cF.N' i; have a9 := cF.N i; have b1 := cF.Y i; have b2 := cF.v i
    have q3 : Continuous fun x => 6 * F.Q i x ^ 2 / F.b i x ^ 3 := (continuous_const.mul (a4.pow 2)).div₀ (a5.pow 3) fun x => (pow_pos (F.b0 i x) 3).ne'
    have q6 : Continuous fun x => 6 * F.Q i x ^ 2 / F.b i x ^ 6 := (continuous_const.mul (a4.pow 2)).div₀ (a5.pow 6) fun x => (pow_pos (F.b0 i x) 6).ne'
    refine ⟨by fun_prop, ?_, by fun_prop, ?_⟩
    · exact (a3.mul c1).mul ((q3.sub (by fun_prop)).add (by fun_prop))
    · exact (b2.mul c1).mul ((((by fun_prop : Continuous fun x => 2 * F.N i x).mul (continuous_const.add q6)).sub continuous_const).add (by fun_prop) |>.add (by fun_prop))
  -- the eight sums
  have E2 := ce cm cT2 cT2'; have C2 := ce cm (φ := fun x => 2 * be F1 F2 i x) (φ' := fun x => 2 * be' F1 F2 i x) (continuous_const.mul cb) (continuous_const.mul cb')
  have E1 := ce clw cT1 cT1'; have C1 := ce clw (φ := fun x => 2 * be F1 F2 i x) (φ' := fun x => 2 * be' F1 F2 i x) (continuous_const.mul cb) (continuous_const.mul cb')
  have eight := Rd8 (A := A) E2.1 E2.2.1 C2.2.2.1 C2.2.2.2 E1.1 E1.2.1 C1.2.2.1 C1.2.2.2
  have e8 := Eq.trans (Rd_congr (A := A) (f := dens c F1 F2 i) (by
    intro x
    have hB : F2.B' i x = F1.B' i x + be' F1 F2 i x := by unfold be'; ring
    have a := alg c.G (r := F1.r i x) (b := F1.b i x) (L := L F1 F2 i x) (F1.N i x) (F2.N i x) (F1.N' i x) (F2.N' i x) (F1.B' i x) (be F1 F2 i x) (be' F1 F2 i x) (F1.Q i x) (F1.ka i) ((low c F1 F2).W c i x) ((mid c F1 F2).W c i x) ((low c F1 F2).g c i x) ((mid c F1 F2).g c i x) ((low c F1 F2).P i x) ((mid c F1 F2).P i x) (F1.c1 i) (F2.c1 i) (F1.nu i) (F1.Y i x) (F2.Y i x) (dY' c F1 F2 i x)
      (D.E1.r0 i x).ne' (F1.b0 i x).ne' (L0 x)
    rw [← bL F1 F2 i x, ← hB] at a
    exact a)) eight
  -- matter
  have mt : 16 * Real.pi * c.G * Mat A m ((mid c F1 F2).ga i) ((mid c F1 F2).X i) (fun x => F2.N i x - F1.N i x * (1 / L F1 F2 i x)) + 8 * Real.pi * c.G * Mat A m (fun j q => (2 * (mid c F1 F2).ga i j q - 1 / (mid c F1 F2).ga i j q) * (mid c F1 F2).N i ((mid c F1 F2).X i j q)) ((mid c F1 F2).X i) (fun x => 2 * be F1 F2 i x)
      ≤ 16 * Real.pi * c.G * Mat A m ((low c F1 F2).ga i) ((low c F1 F2).X i) (fun x => F2.N i x * L F1 F2 i x - F1.N i x) + 8 * Real.pi * c.G * Mat A m (fun j q => (2 * (low c F1 F2).ga i j q - 1 / (low c F1 F2).ga i j q) * (low c F1 F2).N i ((low c F1 F2).X i j q)) ((low c F1 F2).X i) (fun x => 2 * be F1 F2 i x) := by
    have G := c.hG; have pi := Real.pi_pos
    have : 2 * Mat A m ((mid c F1 F2).ga i) ((mid c F1 F2).X i) (fun x => F2.N i x - F1.N i x * (1 / L F1 F2 i x)) + Mat A m (fun j q => (2 * (mid c F1 F2).ga i j q - 1 / (mid c F1 F2).ga i j q) * (mid c F1 F2).N i ((mid c F1 F2).X i j q)) ((mid c F1 F2).X i) (fun x => 2 * be F1 F2 i x)
      ≤ 2 * Mat A m ((low c F1 F2).ga i) ((low c F1 F2).X i) (fun x => F2.N i x * L F1 F2 i x - F1.N i x) + Mat A m (fun j q => (2 * (low c F1 F2).ga i j q - 1 / (low c F1 F2).ga i j q) * (low c F1 F2).N i ((low c F1 F2).X i j q)) ((low c F1 F2).X i) (fun x => 2 * be F1 F2 i x) := by
      unfold Mat
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      refine Finset.sum_le_sum fun j _ => ?_
      have mj := D.mc j; have X := D.E1.cX i j; have g2 := cm.ga i j; have g1 := clw.ga i j
      have q2 : Continuous fun q => 1 / (mid c F1 F2).ga i j q := continuous_const.div₀ g2 fun q => (lt_of_lt_of_le one_pos (ga1 _ i j q)).ne'
      have q1 : Continuous fun q => 1 / (low c F1 F2).ga i j q := continuous_const.div₀ g1 fun q => (lt_of_lt_of_le one_pos (ga1 _ i j q)).ne'
      have n1 := D.E1.cN i; have n2 := D.E2.cN i
      have X2 : Continuous ((mid c F1 F2).X i j) := X
      have X1 : Continuous ((low c F1 F2).X i j) := X
      have N2 : Continuous ((mid c F1 F2).N i) := n2
      have N1 : Continuous ((low c F1 F2).N i) := n1
      have cb2 : Continuous fun x => 2 * be F1 F2 i x := continuous_const.mul cb
      refine two_le hA ((mj.mul g2).mul (cT2.comp X2)) ((mj.mul (((continuous_const.mul g2).sub q2).mul (N2.comp X2))).mul (cb2.comp X2)) ((mj.mul g1).mul (cT1.comp X1)) ((mj.mul (((continuous_const.mul g1).sub q1).mul (N1.comp X1))).mul (cb2.comp X1)) fun q => ?_
      have bp := bit_part (b := F1.b i (F1.X i j q)) (L := L F1 F2 i (F1.X i j q)) (w := F1.w i j q) (β := be F1 F2 i (F1.X i j q)) (M1 := F1.N i (F1.X i j q)) (M2 := F2.N i (F1.X i j q)) (F1.b0 i _) rfl (D.E1.N0 i _).le (D.E2.N0 i _).le
      rw [← bL F1 F2 i] at bp
      have := mul_le_mul_of_nonneg_left bp (D.m0 j q)
      have r1 : (mid c F1 F2).ga i j q = √(1 + F1.w i j q ^ 2 / F2.b i (F1.X i j q) ^ 2) := rfl
      have r2 : (low c F1 F2).ga i j q = √(1 + F1.w i j q ^ 2 / F1.b i (F1.X i j q) ^ 2) := rfl
      have r3 : (mid c F1 F2).X i j q = F1.X i j q := rfl
      have r4 : (low c F1 F2).X i j q = F1.X i j q := rfl
      have r5 : (mid c F1 F2).N i = F2.N i := rfl
      have r6 : (low c F1 F2).N i = F1.N i := rfl
      simp only [r1, r2, r3, r4, r5, r6]
      linarith
    have := mul_le_mul_of_nonneg_left this (show 0 ≤ 8 * Real.pi * c.G by positivity)
    linarith
  unfold en at z1; unfold Fm.cl at z2
  rw [e8]; unfold en Fm.cl
  linarith
end Duo
end Fm
end LCC15
