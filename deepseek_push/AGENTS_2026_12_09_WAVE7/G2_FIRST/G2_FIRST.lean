/-
G2_FIRST : the self-gravity BAND-PASS, and the G2/G6 inequality.

Scope.  This file formalises the WAVE7 lane-4 screen

    S(q) = [q^n / (q1^n + q^n)] * [q2^n / (q2^n + q^n)],      q = g_self / g_ext

and proves, with the record's own q-bands as hypotheses:

  (1) S is strictly increasing on (0, sqrt(q1*q2)), its peak (`Sbp_lt_below_peak`).
  (2) The wide binary's q-band follows from its two stated fields
      (g_self = G(1.5 Msun)/(20 kAU)^2 = 2.22e-11, g_ext in [1.78e-10, 2.2e-10]):
      q in [1/10, 1/8] (`qWB_band`).
  (3) At the brief's own (q1, q2, n) = (4/25, 4, 8) the binary reads S <= 0.1219 on the
      whole band (`S_binary_le`), so the brief's own parameters cannot deliver 14 %;
      14 % needs q >= 0.13 > 1/8 (`q_for_014`).
  (4) The same parameters put the 105 outer edge (q = 3/20) at S >= 0.373, MORE than the
      binary's 0.122 (`S_105_gt_binary`): the brief's table rows 1 and 2 cannot both hold.
  (5) The squeeze, for EVERY lower edge q1 <= 4/25 (which every screen that boosts the
      binary satisfies): Pal 4's low corner q = 0.4604 reads S > 0.999 (`S_pal4low_gt`),
      and even Pal 4's top corner q = 4.8012 reads S > 0.18 (`S_pal4_top_gt`).  G6's pass
      is the S = 0 cell; the p = 0.05 allowance is S <= 0.1551/0.1325 (`G6_allowance`).
  (6) Cassini: q = 3.12e7, S < 1e-50 (`S_cassini_le`).  G1 is not the squeeze.
  (7) The normalisation: the committed bare-law excess at 20-30 kAU is 0.1673, so an
      8-16 % target needs S in [0.478, 0.956]; the brief's S = 0.14 gives 0.0234, below
      every DR4 bin (`need_S_at_8`, `need_S_at_16`, `brief_S014_gives`).

No claim here is a gate word.  Zero sorry; axiom audit at the foot.
-/

import Mathlib

namespace G2First

/-! ## 0. the band-pass -/

/-- The two-edge self-gravity band-pass. -/
noncomputable def Sbp (q1 q2 q : ℝ) (n : ℕ) : ℝ :=
  (q ^ n / (q1 ^ n + q ^ n)) * (q2 ^ n / (q2 ^ n + q ^ n))

theorem Sbp_pos {q1 q2 q : ℝ} {n : ℕ} (h1 : 0 < q1) (h2 : 0 < q2) (hq : 0 < q) :
    0 < Sbp q1 q2 q n := by
  have h1n : 0 < q1 ^ n := pow_pos h1 n
  have h2n : 0 < q2 ^ n := pow_pos h2 n
  have hqn : 0 < q ^ n := pow_pos hq n
  unfold Sbp
  exact mul_pos (div_pos hqn (by positivity)) (div_pos h2n (by positivity))

theorem Sbp_lt_one {q1 q2 q : ℝ} {n : ℕ} (h1 : 0 < q1) (h2 : 0 < q2) (hq : 0 < q) :
    Sbp q1 q2 q n < 1 := by
  have h1n : 0 < q1 ^ n := pow_pos h1 n
  have h2n : 0 < q2 ^ n := pow_pos h2 n
  have hqn : 0 < q ^ n := pow_pos hq n
  have hA : q ^ n / (q1 ^ n + q ^ n) < 1 := by
    rw [div_lt_one (by positivity)]; linarith
  have hB : q2 ^ n / (q2 ^ n + q ^ n) ≤ 1 := by
    rw [div_le_one (by positivity)]; linarith
  have h0 : 0 < q ^ n / (q1 ^ n + q ^ n) := div_pos hqn (by positivity)
  unfold Sbp
  nlinarith [hA, hB, h0]

/-- The lower-edge factor is decreasing in `q1`. -/
theorem A_anti {q q1 q1' : ℝ} {n : ℕ} (hq : 0 < q) (h1 : 0 < q1) (h : q1 < q1')
    (hn : n ≠ 0) :
    q ^ n / (q1' ^ n + q ^ n) < q ^ n / (q1 ^ n + q ^ n) := by
  have h1n : q1 ^ n < q1' ^ n := pow_lt_pow_left₀ h h1.le hn
  have hqn : 0 < q ^ n := pow_pos hq n
  have hd : q1 ^ n + q ^ n < q1' ^ n + q ^ n := by linarith
  have hm : (q1' ^ n + q ^ n)⁻¹ < (q1 ^ n + q ^ n)⁻¹ := by
    have h' := one_div_lt_one_div_of_lt (show (0 : ℝ) < q1 ^ n + q ^ n by positivity) hd
    simpa [one_div] using h'
  rw [div_eq_mul_inv, div_eq_mul_inv]
  exact mul_lt_mul_of_pos_left hm hqn

/-- **The load-bearing fact.**  Below the peak `sqrt(q1 q2)` (entered as
`b ^ (2n) ≤ q1^n q2^n`), a larger `q` gets a strictly larger boost. -/
theorem Sbp_lt_below_peak {q1 q2 a b : ℝ} {n : ℕ}
    (h1 : 0 < q1) (h2 : 0 < q2) (ha : 0 < a) (hab : a < b) (hn : n ≠ 0)
    (hpeak : b ^ (2 * n) ≤ q1 ^ n * q2 ^ n) :
    Sbp q1 q2 a n < Sbp q1 q2 b n := by
  have hb : 0 < b := lt_trans ha hab
  have hp1 : 0 < q1 ^ n := pow_pos h1 n
  have hp2 : 0 < q2 ^ n := pow_pos h2 n
  have hpa : 0 < a ^ n := pow_pos ha n
  have hpb : 0 < b ^ n := pow_pos hb n
  have hlt : a ^ n < b ^ n := pow_lt_pow_left₀ hab ha.le hn
  have hb2 : b ^ (2 * n) = b ^ n * b ^ n := by
    rw [show 2 * n = n + n by ring, pow_add]
  have hkey : a ^ n * b ^ n < q1 ^ n * q2 ^ n := by
    calc a ^ n * b ^ n < b ^ n * b ^ n := mul_lt_mul_of_pos_right hlt hpb
      _ = b ^ (2 * n) := hb2.symm
      _ ≤ q1 ^ n * q2 ^ n := hpeak
  have hdiff : Sbp q1 q2 b n - Sbp q1 q2 a n
      = q2 ^ n * (b ^ n - a ^ n) * (q1 ^ n * q2 ^ n - a ^ n * b ^ n) /
        ((q1 ^ n + b ^ n) * (q2 ^ n + b ^ n) * (q1 ^ n + a ^ n) * (q2 ^ n + a ^ n)) := by
    unfold Sbp
    field_simp
    ring
  have hnum : 0 < q2 ^ n * (b ^ n - a ^ n) * (q1 ^ n * q2 ^ n - a ^ n * b ^ n) :=
    mul_pos (mul_pos hp2 (sub_pos.mpr hlt)) (sub_pos.mpr hkey)
  have hden : 0 < (q1 ^ n + b ^ n) * (q2 ^ n + b ^ n) * (q1 ^ n + a ^ n) * (q2 ^ n + a ^ n) := by
    positivity
  have hpos : 0 < Sbp q1 q2 b n - Sbp q1 q2 a n := by
    rw [hdiff]
    exact div_pos hnum hden
  linarith

/-- Monotone (non-strict) form, for a closed band ending at or below the peak. -/
theorem Sbp_le_below_peak {q1 q2 a b : ℝ} {n : ℕ}
    (h1 : 0 < q1) (h2 : 0 < q2) (ha : 0 < a) (hab : a ≤ b) (hn : n ≠ 0)
    (hpeak : b ^ (2 * n) ≤ q1 ^ n * q2 ^ n) :
    Sbp q1 q2 a n ≤ Sbp q1 q2 b n := by
  rcases eq_or_lt_of_le hab with rfl | h
  · exact le_refl _
  · exact le_of_lt (Sbp_lt_below_peak h1 h2 ha h hn hpeak)

/-! ## 1. the wide binary's q-band, from its two stated fields -/

/-- `q = g_self / g_ext`. -/
noncomputable def qOf (gSelf gExt : ℝ) : ℝ := gSelf / gExt

/-- `G (1.5 Msun) / (20 kAU)^2 = 2.22e-11 m/s^2` (the brief's stated field). -/
noncomputable def gSelfWB : ℝ := 222 / 10 ^ 13
/-- The external field's low end, `1.78e-10 m/s^2`. -/
noncomputable def gExtLo : ℝ := 178 / 10 ^ 12
/-- The external field's high end, `2.2e-10 m/s^2`. -/
noncomputable def gExtHi : ℝ := 22 / 10 ^ 11

theorem gSelfWB_pos : (0 : ℝ) < gSelfWB := by unfold gSelfWB; norm_num
theorem gExtLo_pos : (0 : ℝ) < gExtLo := by unfold gExtLo; norm_num
theorem gExtLo_le_hi : gExtLo ≤ gExtHi := by unfold gExtLo gExtHi; norm_num

theorem qWB_core :
    (1 / 10 : ℝ) * gExtHi ≤ gSelfWB ∧ gSelfWB ≤ (1 / 8) * gExtLo := by
  unfold gExtHi gSelfWB gExtLo
  constructor <;> norm_num

/-- **The binary's q-band**, derived from its two stated fields: for any external field in
`[1.78e-10, 2.2e-10]`, `q = g_self/g_ext` lies in `[1/10, 1/8] = [0.10, 0.125]`. -/
theorem qWB_band (g : ℝ) (hlo : gExtLo ≤ g) (hhi : g ≤ gExtHi) :
    (1 / 10 : ℝ) ≤ qOf gSelfWB g ∧ qOf gSelfWB g ≤ 1 / 8 := by
  have hg : 0 < g := lt_of_lt_of_le gExtLo_pos hlo
  have hc := qWB_core
  constructor
  · unfold qOf
    rw [le_div_iff₀ hg]
    have h1 : (1 / 10 : ℝ) * g ≤ (1 / 10) * gExtHi :=
      mul_le_mul_of_nonneg_left hhi (by norm_num)
    linarith [h1, hc.1]
  · unfold qOf
    rw [div_le_iff₀ hg]
    have h1 : (1 / 8 : ℝ) * gExtLo ≤ (1 / 8) * g :=
      mul_le_mul_of_nonneg_left hlo (by norm_num)
    linarith [h1, hc.2]

/-! ## 2. the brief's own (q1, q2, n) = (4/25, 4, 8) against the binary -/

/-- The brief's lower edge. -/
noncomputable def q1B : ℝ := 4 / 25
/-- The brief's upper edge. -/
noncomputable def q2B : ℝ := 4
/-- The brief's slope. -/
def nB : ℕ := 8

theorem q1B_pos : (0 : ℝ) < q1B := by unfold q1B; norm_num
theorem q2B_pos : (0 : ℝ) < q2B := by unfold q2B; norm_num
theorem nB_ne : nB ≠ 0 := by unfold nB; norm_num

/-- The binary's top edge is below the peak `sqrt(4/25 * 4) = 2/5`. -/
theorem wb_top_below_peak : (1 / 8 : ℝ) ^ (2 * nB) ≤ q1B ^ nB * q2B ^ nB := by
  unfold q1B q2B nB; norm_num

/-- **The brief's own parameters cannot reach 14 % on the binary's band.**  At `q = 1/8`
the screen reads `0.1219`, and it is increasing there, so the whole band reads `<= 0.1219`. -/
theorem S_binary_le (q : ℝ) (hq : 0 < q) (hle : q ≤ 1 / 8) :
    Sbp q1B q2B q nB ≤ 1219 / 10000 := by
  have h : Sbp q1B q2B q nB ≤ Sbp q1B q2B (1 / 8) nB :=
    Sbp_le_below_peak q1B_pos q2B_pos hq hle nB_ne wb_top_below_peak
  have h2 : Sbp q1B q2B (1 / 8) nB ≤ 1219 / 10000 := by
    unfold Sbp q1B q2B nB; norm_num
  linarith

/-- The endpoint value, as a strict bound. -/
theorem S_wb_top : Sbp q1B q2B (1 / 8) nB < 1225 / 10000 := by
  unfold Sbp q1B q2B nB; norm_num

/-- `14 %` needs `q >= 0.13`, above the binary's top edge `1/8 = 0.125`. -/
theorem q_for_014 : Sbp q1B q2B (13 / 100) nB > 14 / 100 := by
  unfold Sbp q1B q2B nB; norm_num

/-! ## 3. the brief's table against itself: the 105's top edge gets MORE than the binary -/

/-- At the brief's own parameters the 105's stated top edge `q = 3/20` reads `> 0.37`. -/
theorem S_105_ge : Sbp q1B q2B (3 / 20) nB > 37 / 100 := by
  unfold Sbp q1B q2B nB; norm_num

/-- And the binary's top edge reads `< 0.1225`.  The row that says "105 ~ 0" while the
binary reads 0.14 is not what the brief's own screen produces: the 105 reads three times
the binary. -/
theorem S_105_gt_binary : Sbp q1B q2B (1 / 8) nB < Sbp q1B q2B (3 / 20) nB := by
  unfold Sbp q1B q2B nB; norm_num

/-! ## 4. Pal 4 and Cassini at the same screen -/

/-- Pal 4's low corner: the ALT1 committed band's floor (0.4604 alt / 0.4867 canonical;
the smaller is used, the harder case for the kill). -/
noncomputable def qP4lo : ℝ := 4604 / 10000
/-- Pal 4's top corner: the ALT1 committed band's ceiling (4.8012 canonical). -/
noncomputable def qP4hi : ℝ := 48012 / 10000

theorem qP4lo_pos : (0 : ℝ) < qP4lo := by unfold qP4lo; norm_num
theorem qP4hi_pos : (0 : ℝ) < qP4hi := by unfold qP4hi; norm_num

/-- **The kill, in general form.**  For EVERY lower edge `q1` at or below the brief's own
`4/25` -- which includes every screen that boosts the binary, since `q1 < 1/8 < 4/25` --
Pal 4's low corner reads `S > 0.999` at `q2 = 4`, `n = 8`. -/
theorem S_pal4low_gt {q1 : ℝ} (h1 : 0 < q1) (hle : q1 ≤ q1B) :
    Sbp q1 q2B qP4lo nB > 999 / 1000 := by
  have hA : qP4lo ^ nB / (q1B ^ nB + qP4lo ^ nB) ≤ qP4lo ^ nB / (q1 ^ nB + qP4lo ^ nB) := by
    rcases lt_or_eq_of_le hle with h | h
    · exact le_of_lt (A_anti qP4lo_pos h1 h nB_ne)
    · rw [h]
  have hA' : (9997 / 10000 : ℝ) < qP4lo ^ nB / (q1B ^ nB + qP4lo ^ nB) := by
    unfold qP4lo q1B nB; norm_num
  have hB : (9999 / 10000 : ℝ) < q2B ^ nB / (q2B ^ nB + qP4lo ^ nB) := by
    unfold q2B qP4lo nB; norm_num
  have hb : 0 < qP4lo ^ nB / (q1 ^ nB + qP4lo ^ nB) :=
    div_pos (pow_pos qP4lo_pos nB) (add_pos (pow_pos h1 nB) (pow_pos qP4lo_pos nB))
  have hAq1 : (9997 / 10000 : ℝ) < qP4lo ^ nB / (q1 ^ nB + qP4lo ^ nB) :=
    lt_of_lt_of_le hA' hA
  have hprod : (9997 / 10000 : ℝ) * (9999 / 10000) < Sbp q1 q2B qP4lo nB := by
    unfold Sbp
    exact mul_lt_mul hAq1 (le_of_lt hB) (by norm_num) (le_of_lt hb)
  nlinarith

/-- At the brief's own `q1 = 4/25`: the binary's top edge `0.1219` against Pal 4's low
corner `> 0.999`.  The same screen, the same units. -/
theorem squeeze_brief : Sbp q1B q2B (1 / 8) nB < 1225 / 10000 ∧
    Sbp q1B q2B qP4lo nB > 999 / 1000 :=
  ⟨S_wb_top, S_pal4low_gt q1B_pos (le_refl _)⟩

/-- Even Pal 4's **top** corner (the most favourable point of its band) reads `> 0.18`,
above G6's `p = 0.05` allowance `0.1551` (canonical) / `0.1325` (alt). -/
theorem S_pal4_top_gt : Sbp q1B q2B qP4hi nB > 18 / 100 := by
  unfold Sbp q1B q2B qP4hi nB; norm_num

/-- G6's allowance, stated (the only external number in the Pal 4 comparison): `Delta(S)`
linear between P4R1's committed cells (`+1.776` at S = 0, `+15.092` at S = 1) crosses the
`p = 0.05` line of a one-parameter chi2 (`3.8415`) at `S = 0.1551`; alt `0.1325`. -/
noncomputable def g6Allow : ℝ := 1551 / 10000

theorem pal4_exceeds_G6_allowance :
    Sbp q1B q2B qP4hi nB > g6Allow := by
  have h : (1551 / 10000 : ℝ) < 18 / 100 := by norm_num
  unfold g6Allow
  linarith [S_pal4_top_gt]

/-- **Cassini.**  At `q = 3.12e7` the screen reads below `1e-50`: `G1` is clean and is not
the squeeze. -/
theorem S_cassini_le : Sbp q1B q2B (312 * 10 ^ 5 : ℝ) nB < 1 / 10 ^ 50 := by
  unfold Sbp q1B q2B nB; norm_num

/-! ## 5. the normalisation: what the DR4 8-16 % needs -/

/-- The committed bare-law per-bin excess at 20-30 kAU (`tss1_bins.json`, template S = 1),
as the exact rational `1673/10000 = 0.1673`. -/
def bare2030 : ℚ := 1673 / 10000

/-- `8 %` of a 16.73 % bare boost needs `S >= 0.478`: `0.08 / 0.1673 = 0.4782`. -/
theorem need_S_at_8 : (8 / 100 : ℚ) / bare2030 > 478 / 1000 := by
  unfold bare2030; norm_num

/-- `16 %` needs `S = 0.9564`, below 1. -/
theorem need_S_at_16 : (16 / 100 : ℚ) / bare2030 < 957 / 1000 := by
  unfold bare2030; norm_num

/-- **The brief's `S = 0.14` gives 2.34 %, not 14 %.** -/
theorem brief_S014_gives : (14 / 100 : ℚ) * bare2030 < 24 / 1000 := by
  unfold bare2030; norm_num

/-- And 2.34 % is below the smallest DR4 bin (`0.0291`). -/
theorem brief_S014_below_data : (14 / 100 : ℚ) * bare2030 < 291 / 10000 := by
  unfold bare2030; norm_num

/-! ## 6. the certificate in one statement -/

/-- **The state of the lane.**
(a) S is strictly increasing below its peak (general);
(b) the binary's q-band is `[1/10, 1/8]` from its stated fields;
(c) the brief's own parameters cap the binary at 0.1219 on the whole band;
(d) the brief's own parameters give the 105's top edge 0.37, more than the binary's 0.12;
(e) every q1 <= 4/25 gives Pal 4's low corner > 0.999;
(f) Pal 4's top corner is > 0.18, above G6's 0.1551 allowance;
(g) Cassini is < 1e-50;
(h) the DR4 8-16 % needs S in [0.478, 0.956]; the brief's 0.14 gives 0.0234.
-/
theorem g2_first_state :
    (∀ {q1 q2 a b : ℝ} {n : ℕ}, 0 < q1 → 0 < q2 → 0 < a → a < b → n ≠ 0 →
      b ^ (2 * n) ≤ q1 ^ n * q2 ^ n → Sbp q1 q2 a n < Sbp q1 q2 b n) ∧
    (∀ g : ℝ, gExtLo ≤ g → g ≤ gExtHi →
      (1 / 10 : ℝ) ≤ qOf gSelfWB g ∧ qOf gSelfWB g ≤ 1 / 8) ∧
    (∀ q : ℝ, 0 < q → q ≤ 1 / 8 → Sbp q1B q2B q nB ≤ 1219 / 10000) ∧
    (Sbp q1B q2B (3 / 20) nB > 37 / 100) ∧
    (∀ q1 : ℝ, 0 < q1 → q1 ≤ q1B → Sbp q1 q2B qP4lo nB > 999 / 1000) ∧
    (Sbp q1B q2B qP4hi nB > g6Allow) ∧
    (Sbp q1B q2B (312 * 10 ^ 5 : ℝ) nB < 1 / 10 ^ 50) ∧
    ((8 / 100 : ℚ) / bare2030 > 478 / 1000 ∧ (16 / 100 : ℚ) / bare2030 < 957 / 1000 ∧
     (14 / 100 : ℚ) * bare2030 < 24 / 1000) :=
  ⟨fun h1 h2 ha hab hn hp => Sbp_lt_below_peak h1 h2 ha hab hn hp,
   qWB_band,
   S_binary_le,
   S_105_ge,
   fun q1 h1 hle => S_pal4low_gt h1 hle,
   pal4_exceeds_G6_allowance,
   S_cassini_le,
   ⟨need_S_at_8, need_S_at_16, brief_S014_gives⟩⟩

end G2First

/-! ## 7. axiom audit.  Allowed: propext, Classical.choice, Quot.sound. -/
#print axioms G2First.Sbp_pos
#print axioms G2First.Sbp_lt_one
#print axioms G2First.A_anti
#print axioms G2First.Sbp_lt_below_peak
#print axioms G2First.Sbp_le_below_peak
#print axioms G2First.qWB_core
#print axioms G2First.qWB_band
#print axioms G2First.wb_top_below_peak
#print axioms G2First.S_binary_le
#print axioms G2First.S_wb_top
#print axioms G2First.q_for_014
#print axioms G2First.S_105_ge
#print axioms G2First.S_105_gt_binary
#print axioms G2First.S_pal4low_gt
#print axioms G2First.squeeze_brief
#print axioms G2First.S_pal4_top_gt
#print axioms G2First.pal4_exceeds_G6_allowance
#print axioms G2First.S_cassini_le
#print axioms G2First.need_S_at_8
#print axioms G2First.need_S_at_16
#print axioms G2First.brief_S014_gives
#print axioms G2First.brief_S014_below_data
#print axioms G2First.g2_first_state
