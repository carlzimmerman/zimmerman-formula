# QW12_SHARE_NINE — frozen criteria (committed alone, before any script or number)

## 1 · The question

Two record lanes ask for the same move: a larger cold share than the fitted 5.41.

- QW10_G13A_THEORY (31155124ad): G13a's outer offset reaches the 2 sL bar at X_req ≈ 7.99
  (native shape) / 7.21 (tracking shape), and zero at 9.07.
- FINAL_CLOSURE §3: G0b's clause D_3 >= 1 needs 8.9683 M_b (canonical) / 9.8998 M_b (alt)
  against the 5.41 share.

This lane grades one number, the share X, on every row that reads it, at
X ∈ {5.41 (control), 7.0, 8.0, 8.9683, 9.8998}, both footings, never pooled.

The share is the cosmic ratio omega_cdm/omega_b: the record's CMB fit has
omega_cdm/omega_b = 0.12094167604861616/0.022356930725653812 = 5.4096 (canonical) and
0.12089295824903992/0.0223368383639658 = 5.4123 (alt). The closure sheet's G14 reads
"by construction (5.41 fitted to the CMB)". So the same number sets the CMB and the halos.

## 2 · Two arms

**Arm C (one number):** X sets omega_cdm = X · omega_b in the CMB AND the halo share.
**Arm L (local share, information on a second constant):** the cosmic share stays 5.41
(G14 untouched); a separate halo share X_L sets Mfair = X_L M_bt at r_ta. Arm L adds a
fitted constant and is reported with the conservation line S (§5).

## 3 · Rows and graders (each executed read-only; one change per row)

- **G14 (Arm C only).** The record's Planck 2018 Plik-lite v22 likelihood
  (`closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/even_frame/einstein/spectra/likelihood/score.py`,
  class `Likelihood`, its six SHA-256-pinned data files, A profiled with its 0.0025 prior).
  Theory: lensed TT/TE/EE from CLASS (python `classy`), the record's per-footing fit
  (h, omega_b, ln10^10 A_s, n_s, tau, Y_He from the record's BBN file), with
  omega_cdm = X · omega_b. omega_b is FIXED at the footing's value (BBN).
  Profiled over h, n_s, ln A_s (tau fixed; A_s absorbs A_s e^-2tau at high ell).
  Statistic: Delta chi2(X) = chi2_prof(X) - chi2_prof(control X = record fit ratio).
  **G14 PASSES iff Delta chi2 <= 6.18** (2 sigma, 2 parameters), each footing.
  Report-only beside: the same with omega_b also free, printing the best omega_b against
  the BBN window [0.0207, 0.0237] ([lit, check]); this enters no word.
- **G13a.** QW10_G13A_THEORY's chain (`qw10_chain.py`, OCS1 formula, ESH1 statistic), its
  share slot `x:X` (Mfair and f_c), both shapes (native tail; `cont:track`), both h cells
  (0.672, 0.686). **PASSES iff |L_out| <= 2 sL = 0.055652074 in both h cells** on the
  same set QW10 graded L0 on. The chain's profile is footing-identical (QW10 K4); printed
  for both footings, never pooled.
- **G11a.** FBR1's grader (`fbr1_g11a.py`, KRR1 harness, rule 6's adopted layout, variant c
  as the word). One change: the layout's cold mass outside R_set is rescaled so its value at
  x_ta becomes X_layout · X/5.41, continuously at x_set:
  `M3'(x) = M3(x)` for x <= x_set;
  `M3'(x) = M3s + (X_layout·X/5.41 - M3s)/(X_layout - M3s) · (M3(x) - M3s)` for x > x_set,
  M3s = M3(x_set). Inside R_set the law is untouched. Word by FBR1's own `word_of`.
- **G0b.** Clause 1 (conservation): PASS iff X >= 8.9683 (canonical) / 9.8998 (alt).
  Clause 2 (delivery: the action's own clock flow, QW7D_G0B_PHASE 39.223x/42.656x short) is
  carried; check KN-G0b greps the QW7D scripts for any read of the share. G0b's word needs
  both clauses; with clause 2 carried short, G0b stays FAILS unless KN-G0b shows the flow
  reads X.
- **Rows that do not read the share** (G1, G2, G3, G4, G5, G6, G7, G8, G9, G10, G12, G15,
  G16): carried at their closure-sheet words, NOT regraded. Check KN greps each row's
  record grader named on the closure sheet that is present on disk for a read of 5.41 /
  NAT_RRAT / share; any hit is printed and that row is marked "reads share, not regraded".

## 4 · Controls and twins (before any graded number)

- K1: the Plik-lite known answer (Dl_planck2015fit.dat loglike -291.33481235418026, 1e-9).
- K2: classy at the record fit, A profiled: chi2 within 2.0 of the record's dust rows
  585.784 (canonical) / 585.398 (alt). A larger gap is a departure, not a stop; the lane's
  Delta chi2 is always against its own control.
- K3: the QW10 chain BASE reproduces L0 0.2392359240717483 (h 0.672) / 0.2518749101795024
  (h 0.686) to 1e-9, and V1 (x:5.41) reproduces its committed value.
- K4: FBR1 at the unscaled layout (X = 5.41 in the rescale) reproduces chi2 546.7336303534371
  (canonical) / 548.9640197837648 (alt) to 1e-6.
- K5: the classy output's omega_cdm/omega_b equals the requested X to 1e-9 (label check).
- T1 (G14 twin): a run labelled X = 9.8998 but computed at the control ratio must be caught
  by K5 (DETECTED) .
- T2 (G13a twin): the X = 9.8998 run with the share set only in Mfair and f_c left at the
  control value must differ from the full run (|dL| > 1e-3) — the slot reaches both places.
- T3 (G11a twin): the rescale with the inverted ratio (5.41/X) must move the G1M logA the
  opposite way from the real rescale.

## 5 · Conservation line S (Arm L)

The record's Mfair = X M_bt at r_ta IS the fair share. A local share X_L above the cosmic
5.41 needs cold mass beyond the fair share at turnaround: excess fraction X_L/5.41 - 1. The
record's segregation lanes (QW7_TWOFLUID_BOGOLIUBOV, QW7_HYDROSTATIC_FLUID,
QW7_POLYTROPE_FLUID, RCM1) found no mechanism that supplies it. S prints the excess; S
FAILS for any X_L > 5.41 with no supplying mechanism on record.

## 6 · Words

- **ONE-NUMBER-CLOSES**: some X >= 7 passes G14 on both footings AND G13a AND G11a.
- **ONE-NUMBER-FAILS**: no X >= 7 passes G14 on a footing (printed per footing).
- Arm L word: **LOCAL-SHARE-MOVES-ROWS** (list of rows that pass at which X_L, S printed)
  or **LOCAL-SHARE-MOVES-NOTHING**.
- The tally is printed per footing for each X: rows passing / failing / carried.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
