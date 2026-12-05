/-
GTL4 twins: each TWIN_ declaration is one theorem of GTL4.lean with one planted change (a literal moved across its
line, tagged /- planted <id> -/, or the claim reversed, marked "REVERSED"). Every twin MUST FAIL to compile, with the
error inside its own declaration. Each twin is its own declaration so a failure in one cannot hide another.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

namespace GTL4_MUTATE

inductive Word | passes | fails | notDecided
  deriving DecidableEq, Repr

def agg (ws : List Word) : Word :=
  if Word.fails ∈ ws then Word.fails else if Word.notDecided ∈ ws then Word.notDecided else Word.passes

inductive SWord | passes | passesTrivially | equalsTheLaw | dependsUntested | noPower | fails
  deriving DecidableEq, Repr

def mapS : SWord → Word
  | SWord.passes => Word.passes
  | SWord.passesTrivially => Word.passes
  | SWord.equalsTheLaw => Word.passes
  | SWord.dependsUntested => Word.notDecided
  | SWord.noPower => Word.notDecided
  | SWord.fails => Word.fails

inductive Mark | indep | holds | notRecomputed
  deriving DecidableEq, Repr

def soleNR (rs : List Mark) : Bool := rs.all (fun m => m == Mark.notRecomputed)

def clause1Literal (doors : List (List Mark)) : Bool := doors.all (fun rs => rs.all (fun m => m != Mark.notRecomputed))

inductive A3Word | failsAtP9Too | reopened | neither
  deriving DecidableEq, Repr

def a3Literal (doors : List (List Mark)) : A3Word :=
  if clause1Literal doors && !(doors.any soleNR) then A3Word.failsAtP9Too
  else if doors.any soleNR then A3Word.reopened else A3Word.neither

def doorsP9 : List (List Mark) := [[Mark.notRecomputed, Mark.holds], [Mark.indep, Mark.indep]]

noncomputable def p4dof (x : ℝ) : ℝ := Real.exp (-(x / 2)) * (1 + x / 2)

lemma exp_ge_pow4 (y : ℝ) (hy : 0 ≤ y) : (1 + y / 4) ^ 4 ≤ Real.exp y := by
  have h := Real.add_one_le_exp (y / 4)
  have h0 : 0 ≤ 1 + y / 4 := by linarith
  have e : Real.exp y = Real.exp (y / 4) ^ 4 := by
    rw [← Real.exp_nat_mul]
    congr 1
    push_cast
    ring
  rw [e]
  exact pow_le_pow_left₀ h0 (by linarith) 4

lemma p4dof_lt (x : ℝ) (hx : 0 ≤ x) (hbig : 20 * (1 + x / 2) < (1 + x / 8) ^ 4) : p4dof x < 1 / 20 := by
  unfold p4dof
  have he := exp_ge_pow4 (x / 2) (by linarith)
  have e8 : (1 + x / 2 / 4) = 1 + x / 8 := by ring
  rw [e8] at he
  have hpos := Real.exp_pos (x / 2)
  rw [Real.exp_neg, inv_mul_eq_div, div_lt_iff₀ hpos]
  linarith

/-- TWIN of G0b_glue: the hypothesis hNo (NOGO1.no_go's conclusion) dropped. Must fail. -/
theorem TWIN_G0b_glue {Route : Type} (Req : Route → Prop) (Derived : Prop)
    (hRoute : Derived → ∃ ρ, Req ρ) : ¬ Derived := by
  intro hD
  obtain ⟨ρ, hρ⟩ := hRoute hD
  exact hNo ρ hρ

/-- TWIN of G0b_delivery: planted g0b.deliv.seeded.hi -> 120. Must fail. -/
theorem TWIN_G0b_delivery :
    (/- fact g0b.deliv.seed.hi -/ (7 : ℚ)) < 100 ∧ (/- planted g0b.deliv.seeded.hi -/ (120 : ℚ)) < 100 := by
  norm_num

/-- TWIN of G0b_A3_literal_neither: REVERSED, claims the literal reading gives FAILS AT P9 TOO. Must fail. -/
theorem TWIN_G0b_A3_literal_neither : a3Literal doorsP9 = A3Word.failsAtP9Too := by decide

/-- TWIN of G0b_A3_no_sole_NR: REVERSED, claims some door is shut only by NOT RECOMPUTED items. Must fail. -/
theorem TWIN_G0b_A3_no_sole_NR : doorsP9.any soleNR = true := by decide

/-- TWIN of G8cA_canonical: planted ac18.c.r1.ctr -> 1.30 (observer inside the cone). Must fail. -/
theorem TWIN_G8cA_canonical :
    ((/- planted ac18.c.r1.ctr -/ (130 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.c.r1.dv -/ (36 / 10 ^ 68 : ℚ)) ∧
      0 < (/- fact ac18.c.r1.dO -/ (6 / 10 ^ 77 : ℚ))) ∧
    ((/- fact ac18.c.r2.ctr -/ (3 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.c.r2.dv -/ (35 / 10 ^ 73 : ℚ)) ∧
      0 < (/- fact ac18.c.r2.dO -/ (3 / 10 ^ 83 : ℚ))) ∧
    (/- fact line.ac18.floor -/ (10 ^ 6 : ℚ)) < (/- fact ac18.floorratio -/ (4 * 10 ^ 15 : ℚ)) := by
  norm_num

/-- TWIN of G8cA_alt: planted ac18.floorratio -> 4e5 (below the 1e6 line). Must fail. -/
theorem TWIN_G8cA_alt :
    ((/- fact ac18.a.r1.ctr -/ (30 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.a.r1.dv -/ (92 / 10 ^ 68 : ℚ)) ∧
      0 < (/- fact ac18.a.r1.dO -/ (2 / 10 ^ 76 : ℚ))) ∧
    ((/- fact ac18.a.r2.ctr -/ (3 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.a.r2.dv -/ (89 / 10 ^ 73 : ℚ)) ∧
      0 < (/- fact ac18.a.r2.dO -/ (3 / 10 ^ 82 : ℚ))) ∧
    (/- fact line.ac18.floor -/ (10 ^ 6 : ℚ)) < (/- planted ac18.floorratio -/ (4 * 10 ^ 5 : ℚ)) := by
  norm_num

/-- TWIN of G8cA_label: planted ac18.a.r1.dv -> 0 (no signal on alt). Must fail. -/
theorem TWIN_G8cA_label :
    ((/- fact ac18.c.r1.ctr -/ (30 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.c.r1.dv -/ (36 / 10 ^ 68 : ℚ)) ∧
      0 < (/- fact ac18.c.r1.dO -/ (6 / 10 ^ 77 : ℚ))) ∧
    ((/- fact ac18.a.r1.ctr -/ (30 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- planted ac18.a.r1.dv -/ (0 : ℚ)) ∧
      0 < (/- fact ac18.a.r1.dO -/ (2 / 10 ^ 76 : ℚ))) := by
  norm_num

/-- TWIN of G8c_aniso_canonical: planted ac18.x.c -> 0 (isotropic, KA1), the anisotropy then vanishes. Must fail. -/
theorem TWIN_G8c_aniso_canonical (α : ℚ) (hα : 0 ≤ α) :
    0 < 2 * (/- planted ac18.x.c -/ (0 : ℚ)) / (α * (1 + (/- planted ac18.x.c -/ (0 : ℚ))) ^ 2 + 2) := by
  have h : 0 ≤ α * (1 + (0 : ℚ)) ^ 2 := mul_nonneg hα (by norm_num)
  apply div_pos (by norm_num)
  linarith

/-- TWIN of G8c_aniso_alt: the alpha >= 0 hypothesis dropped (a ghost-side alpha can zero the denominator). Must fail. -/
theorem TWIN_G8c_aniso_alt (α : ℚ) :
    0 < 2 * (/- fact ac18.x.a -/ (26 / 10 ^ 1 : ℚ)) / (α * (1 + (/- fact ac18.x.a -/ (26 / 10 ^ 1 : ℚ))) ^ 2 + 2) := by
  apply div_pos (by norm_num)
  nlinarith

/-- TWIN of G10c_AGC_canonical: planted qx4.agc.c.p -> 0.06 (above the RESCUED line). Must fail. -/
theorem TWIN_G10c_AGC_canonical :
    (/- planted qx4.agc.c.p -/ (6 / 10 ^ 2 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact sv4.agc.c.p -/ (7 / 10 ^ 22 : ℚ)) < (/- fact line.sv4.notrescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact sv4.agc.c.bound -/ (18 / 10 ^ 3 : ℚ)) < (/- fact sv4.agc.c.edge -/ (70 / 10 ^ 3 : ℚ)) ∧
    (/- fact sv4.agc.c.edge -/ (70 / 10 ^ 3 : ℚ)) ≤ (/- fact sv4.agc.c.mond -/ (14 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- TWIN of G10c_AGC_alt: planted sv4.agc.a.bound -> 0.075 (above the window's lower edge). Must fail. -/
theorem TWIN_G10c_AGC_alt :
    (/- fact qx4.agc.a.p -/ (315 / 10 ^ 179 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact sv4.agc.a.p -/ (3 / 10 ^ 29 : ℚ)) < (/- fact line.sv4.notrescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- planted sv4.agc.a.bound -/ (75 / 10 ^ 3 : ℚ)) < (/- fact sv4.agc.a.edge -/ (71 / 10 ^ 3 : ℚ)) ∧
    (/- fact sv4.agc.a.edge -/ (71 / 10 ^ 3 : ℚ)) ≤ (/- fact sv4.agc.a.mond -/ (13 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- TWIN of G10c_Malin_canonical: planted qx4.malA2.c.p -> 0.14. Must fail. -/
theorem TWIN_G10c_Malin_canonical :
    (/- fact qx4.mal.c.p -/ (381 / 10 ^ 13 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- planted qx4.malA2.c.p -/ (14 / 10 ^ 2 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- TWIN of G10c_Malin_alt: planted qx4.mal.a.p -> 0.11. Must fail. -/
theorem TWIN_G10c_Malin_alt :
    (/- planted qx4.mal.a.p -/ (11 / 10 ^ 2 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact qx4.malA2.a.p -/ (713 / 10 ^ 21 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- TWIN of G10c_Malin_SV4_canonical: planted sv4.mal.c.chi2 -> 5.61 (p about 0.23). Must fail. -/
theorem TWIN_G10c_Malin_SV4_canonical : p4dof (/- planted sv4.mal.c.chi2 -/ (561 / 10 ^ 2 : ℝ)) < 1 / 20 :=
  p4dof_lt _ (by norm_num) (by norm_num)

/-- TWIN of G10c_Malin_SV4_alt: planted sv4.mal.a.chi2 -> 7.14. Must fail. -/
theorem TWIN_G10c_Malin_SV4_alt : p4dof (/- planted sv4.mal.a.chi2 -/ (714 / 10 ^ 2 : ℝ)) < 1 / 20 :=
  p4dof_lt _ (by norm_num) (by norm_num)

/-- TWIN of G10c_HUD_canonical: planted hiw1.h.c.hi -> -0.05 (above -0.10). Must fail. -/
theorem TWIN_G10c_HUD_canonical :
    (/- planted hiw1.h.c.hi -/ (-5 / 10 ^ 2 : ℚ)) < (/- fact line.hiw1.low -/ (-10 / 10 ^ 2 : ℚ)) ∧
    ¬ ((/- fact hiw1.f.c.hi -/ (-38 / 10 ^ 3 : ℚ)) < (/- fact line.hiw1.low -/ (-10 / 10 ^ 2 : ℚ))) ∧
    (/- fact line.cdt1.diag -/ (3 / 10 ^ 1 : ℚ)) < |(/- fact cdt1.c.hud -/ (-64 / 10 ^ 2 : ℚ)) - (/- fact cdt1.c.ctl -/ (5 / 10 ^ 3 : ℚ))| := by
  norm_num [abs_lt, abs_le, abs_of_neg]

/-- TWIN of G10c_HUD_alt: planted cdt1.a.hud -> -0.28 (difference 0.25 < 0.3). Must fail. -/
theorem TWIN_G10c_HUD_alt :
    (/- fact line.cdt1.diag -/ (3 / 10 ^ 1 : ℚ)) < |(/- planted cdt1.a.hud -/ (-28 / 10 ^ 2 : ℚ)) - (/- fact cdt1.a.ctl -/ (-3 / 10 ^ 2 : ℚ))| := by
  norm_num [abs_lt, abs_le, abs_of_neg]

/-- TWIN of G11b_row12_KA3b: planted ko2.pull -> 2.99. Must fail. -/
theorem TWIN_G11b_row12_KA3b :
    (/- fact line.ko2.ka3b -/ (3 : ℚ)) < (/- planted ko2.pull -/ (299 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- TWIN of G11b_row13_KAN_canonical: planted rgk1.kan.out -> 0. Must fail. -/
theorem TWIN_G11b_row13_KAN_canonical : (0 : ℚ) < (/- planted rgk1.kan.out -/ (0 : ℚ)) := by
  norm_num

/-- TWIN of G11b_word: planted word, both rows PASSES. Must fail. -/
theorem TWIN_G11b_word :
    agg [mapS (/- planted f6.r12 -/ SWord.passes), mapS (/- planted f6.r13 -/ SWord.passes)] = Word.notDecided := by
  decide

/-- TWIN of G11b_beside: planted rgk1.a.early.d -> 1.92. Must fail. -/
theorem TWIN_G11b_beside :
    (/- fact line.a4.d -/ (2 : ℚ)) < |(/- fact rgk1.c.early.d -/ (492 / 10 ^ 2 : ℚ))| ∧
    (/- fact line.a4.d -/ (2 : ℚ)) < |(/- planted rgk1.a.early.d -/ (192 / 10 ^ 2 : ℚ))| := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G13b_lines: planted rb1.xcop.lo -> 1.005 (lower end above 1: gate 1 FAILS). Must fail. -/
theorem TWIN_G13b_lines :
    ¬ ((/- fact line.rb1.g1 -/ (1 : ℚ)) < (/- planted rb1.xcop.lo -/ (1005 / 10 ^ 3 : ℚ))) ∧
    ¬ ((/- fact rb1.xcop.hi -/ (1259 / 10 ^ 3 : ℚ)) < (/- fact line.rb1.t2 -/ (85 / 10 ^ 2 : ℚ))) ∧
    (/- planted rb1.xcop.lo -/ (1005 / 10 ^ 3 : ℚ)) < (/- fact line.rb1.g1 -/ (1 : ℚ)) ∧
    (/- fact line.rb1.g1 -/ (1 : ℚ)) < (/- fact rb1.xcop.hi -/ (1259 / 10 ^ 3 : ℚ)) := by
  norm_num

/-- TWIN of G13b_word: planted sc.r15 -> PASSES TRIVIALLY. Must fail. -/
theorem TWIN_G13b_word :
    agg [mapS (/- word sc.r14 -/ SWord.passesTrivially), mapS (/- planted sc.r15 -/ SWord.passesTrivially),
      mapS (/- word sc.r16 -/ SWord.passesTrivially)] = Word.notDecided := by
  decide

/-- TWIN of G13c_brackets: planted rb1.s0.sub -> -1.58 (S0 would pass; brackets agree). Must fail. -/
theorem TWIN_G13c_brackets :
    (|(/- fact rb1.s1.main -/ (-45 / 10 ^ 2 : ℚ))| ≤ (/- fact line.rb1.zl -/ (2 : ℚ)) ∧
      |(/- fact rb1.s1.sub -/ (37 / 10 ^ 2 : ℚ))| ≤ (/- fact line.rb1.zl -/ (2 : ℚ))) ∧
    (|(/- fact rb1.s12.main -/ (2 / 10 ^ 2 : ℚ))| ≤ (/- fact line.rb1.zl -/ (2 : ℚ)) ∧
      |(/- fact rb1.s12.sub -/ (-111 / 10 ^ 2 : ℚ))| ≤ (/- fact line.rb1.zl -/ (2 : ℚ))) ∧
    (/- fact line.rb1.zl -/ (2 : ℚ)) < |(/- planted rb1.s0.sub -/ (-158 / 10 ^ 2 : ℚ))| := by
  norm_num [abs_lt, abs_le, abs_of_neg]

/-- TWIN of G13c_word: planted sc.r19 -> FAILS (the map then gives FAILS, not NOT DECIDED). Must fail. -/
theorem TWIN_G13c_word : mapS (/- planted sc.r19 -/ SWord.fails) = Word.notDecided := by
  decide

/-- TWIN of G13d_row18: planted go2.delta16 -> 5.50 (turnaround reached). Must fail. -/
theorem TWIN_G13d_row18 :
    (/- fact line.go2.rta -/ (555 / 10 ^ 2 : ℚ)) ≤ (/- planted go2.delta16 -/ (550 / 10 ^ 2 : ℚ)) ∧
    (/- fact go2.jk -/ (12 : ℚ)) < (/- fact line.go2.jk -/ (27 : ℚ)) ∧
    (/- fact line.go2.sig -/ (20 / 10 ^ 2 : ℚ)) < (/- fact go2.sig.lo -/ (9 / 10 ^ 1 : ℚ)) := by
  norm_num

/-- TWIN of G13d_word: planted sc.r18 -> PASSES and sc.r17 -> PASSES. Must fail. -/
theorem TWIN_G13d_word :
    agg [mapS (/- planted sc.r17 -/ SWord.passes), mapS (/- planted sc.r18 -/ SWord.passes)] = Word.notDecided := by
  decide

/-- TWIN of R25_canonical_KL1: planted r25.c.E075.g -> 1.982. Must fail. -/
theorem TWIN_R25_canonical_KL1 :
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.c.Ec3.g -/ (2203 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.c.Ec2.g -/ (2193 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.c.E05.g -/ (2200 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- planted r25.c.E075.g -/ (1982 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.c.E1.g -/ (2224 / 10 ^ 3 : ℚ)) := by
  norm_num

/-- TWIN of R25_alt_KL1: planted r25.a.E075.g -> 1.978. Must fail. -/
theorem TWIN_R25_alt_KL1 :
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.a.Ec3.g -/ (2210 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.a.Ec2.g -/ (2202 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.a.E05.g -/ (2195 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- planted r25.a.E075.g -/ (1978 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.a.E1.g -/ (2197 / 10 ^ 3 : ℚ)) := by
  norm_num

/-- TWIN of R25_canonical_P4: planted r25.c.E075.p -> 0.00277. Must fail. -/
theorem TWIN_R25_canonical_P4 :
    (/- fact r25.c.Ec3.p -/ (215 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.c.Ec2.p -/ (243 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.c.E05.p -/ (242 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- planted r25.c.E075.p -/ (277 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    ¬ ((/- fact r25.c.E1.p -/ (304 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ))) := by
  norm_num

/-- TWIN of R25_alt_P4: planted r25.a.E1.p -> 0.00189 (E1 would also be excluded). Must fail. -/
theorem TWIN_R25_alt_P4 :
    (/- fact r25.a.Ec3.p -/ (129 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.a.Ec2.p -/ (190 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.a.E05.p -/ (167 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.a.E075.p -/ (228 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    ¬ ((/- planted r25.a.E1.p -/ (189 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ))) := by
  norm_num

/-- TWIN of R21_alt: planted xj1.ec3.a -> 3.37. Must fail. -/
theorem TWIN_R21_alt : (/- fact line.frz1 -/ (4 : ℚ)) < (/- planted xj1.ec3.a -/ (337 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- TWIN of R36_canonical: planted rb2.c.df2.e -> 0.435 (DF2 not LOW). Must fail. -/
theorem TWIN_R36_canonical :
    (/- fact rb2.c.df2.E -/ (-743 / 10 ^ 3 : ℚ)) + 2 * (/- planted rb2.c.df2.e -/ (435 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.c.df4.E -/ (-943 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.c.df2.EB -/ (-743 / 10 ^ 3 : ℚ)) + 2 * (/- planted rb2.c.df2.e -/ (435 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.c.df4.EB -/ (-943 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 := by
  norm_num

/-- TWIN of R36_alt: planted rb2.a.df4.e -> 0.545 (DF4 not LOW). Must fail. -/
theorem TWIN_R36_alt :
    (/- fact rb2.a.df2.E -/ (-781 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.a.df4.E -/ (-981 / 10 ^ 3 : ℚ)) + 2 * (/- planted rb2.a.df4.e -/ (545 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.a.df2.EB -/ (-781 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.a.df4.EB -/ (-981 / 10 ^ 3 : ℚ)) + 2 * (/- planted rb2.a.df4.e -/ (545 / 10 ^ 3 : ℚ)) < 0 := by
  norm_num

/-- TWIN of RKZ_canonical: planted p4.c.chi2 -> 57.4. Must fail. -/
theorem TWIN_RKZ_canonical : (/- fact line.p4.q -/ (675 / 10 ^ 1 : ℚ)) < (/- planted p4.c.chi2 -/ (574 / 10 ^ 1 : ℚ)) := by
  norm_num

/-- TWIN of RKZ_alt: planted p4.a.chi2 -> 50.7. Must fail. -/
theorem TWIN_RKZ_alt : (/- fact line.p4.q -/ (675 / 10 ^ 1 : ℚ)) < (/- planted p4.a.chi2 -/ (507 / 10 ^ 1 : ℚ)) := by
  norm_num

end GTL4_MUTATE
