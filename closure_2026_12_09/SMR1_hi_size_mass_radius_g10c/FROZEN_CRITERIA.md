# SMR1 FROZEN CRITERIA: G10c at each HUD's own HI size-mass radius, scatter propagated (2026-12-09)

Lane SMR1 (id checked free: `ls closure_2026_12_09/`, `git log --oneline -60`). Started from Carl's words in chat
2026-12-09, "we need it closed bro keep thinking of crispy paths". Frozen and committed BEFORE the real read (the
scatter Monte Carlo, the 8-row grade, the SPARC convention check and the alt-footing runs at the new radius). Any
later change is a numbered DEPARTURE in `RESULT.md`. Not blind: the author has read RHI_MEASURE's REPORT (canonical
footing only: raw W16 route 3,043 feasible, calibrated route 3,915 feasible, record 3 rh 0 feasible). Information
only: adopts nothing, changes no gate word (a word change is Carl's decision). kappa = 1/2 and 5.41 FITTED.
Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m s^-2), never pooled. Law nu(y) = 1/2 + sqrt(1/4 + 1/y).
No network; no fetch (none is needed: every input below is committed or already on disk).

## 0. Inputs (all committed or on disk; nothing fetched)

| input | where |
|---|---|
| the 105 rows (D, nu, y at 3 rh; logMHI, e_logMHI, rh, M*, Mgas, assembled q error) | `deepseek_push/AGENTS_2026_12_09_WAVE8/RHI_MEASURE/rhi_assemble.py` (`assemble()`), which reads `hiw1_table.csv`, the Leisman+2017 TSV and G10C_KEY's `keydata.py` |
| the size-mass relation | Wang+2016, `log10 D_HI[kpc] = 0.506 log10 M_HI[Msun] - 3.293`, D_HI the diameter at Sigma_HI = 1 Msun pc^-2. Committed in `closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py` (line 183) and `rhi_assemble.py` (W16_SLOPE, W16_ZERO); the intrinsic scatter **0.06 dex** is the value committed in `hunt_2026/h31_almost_dark_btfr.py` line 190 (two other committed files mark it "from memory"; it is checked on data below, K5) |
| FRIDA I Table 2 (12 UDGs with measured R_HI at 1 Msun pc^-2) | `hiw1.py` literal `T2` |
| SPARC Table 1 (MHI, RHI at 1 Msun pc^-2) and the 153-row chain | `real_research/data/SPARC_Lelli2016c.mrt`; `keydata.load_sparc()` |
| the 8 resolved HUDs and the 8-18 kpc statement | `rhi_assemble.resolved_subsample()` (MP2019 source on disk, `_external_data/hiw1/mp2019/sample62.tex`, provenance-checked at run time) |
| the band-pass grader, grid, four words, CIs, W3 | G10C_FIRST (`deepseek_push/AGENTS_2026_12_09_WAVE7/G10C_FIRST/g10c_first.py`), copied unchanged into RHI_MEASURE's `rhi_measure.py`; the alt footing as G10C_FIRST section 6 |

**What the record does NOT have (stated before the read).** No per-object measured R_HI exists on disk for any of the
8 resolved HUDs. MP2019's Table 1 lists distance, inclination, M_bar, M_HI/M*, V_circ, mu, colour per galaxy but no
HI radius; the only radius statement is the population sentence "extends out to radii ~ 8-18 kpc" for its six
kinematic galaxies (five of them in the 105). Per-object radii would need Gault et al. / Mancera Pina+2020 tables,
which are NOT on disk; fetching them needs Carl's typed GO. So the "8 measured rows" leg is a **range check**, not a
per-object comparison, and it is labelled as such.

## 1. The radius rule and the convention, explicitly

- Size-mass radius per row (PRIMARY, no calibration, no fitted k):
  `R_HI,i = 0.5 * 10^(0.506 * logMHI_i - 3.293) kpc` (the 0.5 turns the diameter into a radius; same 1 Msun pc^-2
  isophote as SPARC's RHI and FRIDA's R_HI).
- Secondary (RHI_MEASURE's primary): `R_HI,cal,i = R_HI,i / 0.869` (median W16/measured on the 12 FRIDA UDGs).
- **Grader radius.** The grader's q is `q_i = g_self(R_out,i) / g_ext`, `g_ext = 0.015 a0`, point mass M_b:
  `q_i = (y_i / 0.015) * (3 rh_i / R_out,i)^2`, with y_i the committed canonical `g_N/a0` at 3 rh. The record grades at
  `R_out = 3 rh` (k = 3). The Wave 7 brief that defined the G10c band-pass grades the 105 at `R_out = 3 R_HI`;
  so `k_i = 3 R_HI,i / rh_i` and `q_i = (y_i/0.015)(rh_i/R_HI,i)^2`. That brief's 3 R_HI is ADOPTED HERE AS THE
  PRIMARY CONVENTION (it is the radius RHI_MEASURE tested), and it is NOT derived. D (the residual) stays the
  committed value measured at 3 rh; only q moves with the radius (G10C_FIRST/RHI_MEASURE construction).
- **Like-for-like convention check (route L, diagnostic, not the word).** SPARC is graded at the mean of its outer
  three tabulated radii, R_S. Compute `c_S = median over the SPARC chain rows with RHI > 0 of R_S / RHI`. Route L grades
  the 105 at `R_out,i = c_S * R_HI,i` (the same multiple of the 1 Msun pc^-2 radius at which SPARC is graded). If route
  L fails while P passes, the pass depends on grading HUDs further out (in units of R_HI) than SPARC; that is reported
  as the main caveat.
- Alt footing: as G10C_FIRST section 6: HUD `Dalt = D_N - log10 nu(y a0c/a0a)`, SPARC `Dalt` from
  `sparc_row_pred(r, a0_alt)`, each CI shifted by its own sample's alt-minus-canonical baseline; q is the same
  number in both footings (G10C_FIRST's convention: g_ext is 0.015 of the canonical-footing a0 in both).

## 2. The grader (unchanged from G10C_FIRST / RHI_MEASURE)

`S(q) = [q^n/(q1^n+q^n)][q2^n/(q2^n+q^n)]`, `D_pred = D + log10[nu/(1+S(nu-1))]`; grid q1 0.02-300 (80 log),
q2 0.6-3000 (80 log), n in {1,2,3,4,6,8,12,16,24,32,48}. A grid point is FEASIBLE when: 105 median D_pred >= -0.10;
SPARC all / faint / gas-rich medians inside (-0.034,+0.031) / (-0.235,+0.032) / (-0.078,+0.084) (alt: shifted);
SPARC rms of the injected correction <= W3 = sqrt(0.0660^2 - 0.0563^2) = 0.0344 dex.

## 3. Known-answer controls (must reproduce before the real read is believed; canonical)

- K1 record 3 rh: **0 feasible, best 105 median -0.566 (to 3 dp), AUC 0.714**.
- K2 calibrated per row (k median 10.02): **3,915 feasible, AUC 1.000, best-loss rms 0.0266** (to 4 dp).
- K3 raw W16 per row: **3,043 feasible** (RHI_MEASURE's value).
- K4 FRIDA calibration: W16/measured median **0.869** (3 dp), scatter **0.024 dex**.
- If any of K1-K4 fails, the lane stops and reports NOT EVALUABLE (harness broken).

Checks on the convention (computed, reported, not pass/fail on the lane):
- K5 W16 on SPARC: `log10(R_HI,W16 / RHI_SPARC)` over the SPARC chain rows with MHI > 0 and RHI > 0: median and
  rms. The relation's zero point and scatter on an independent sample measured at the same isophote.
- K6 c_S (route L multiplier), median and 16-84.

## 4. Monte Carlo (per row, seed fixed)

- **MC-R (primary):** N = 300 draws per footing. In each draw every one of the 105 gets an independent
  `log10 R_HI,i += N(0, 0.06)`, so `log10 q_i -= 2 * delta_i`. The FULL grid is re-scanned; a draw PASSES when it has
  >= 1 feasible point. `f_R` = passing fraction. SPARC is held at its central q (the scatter asked about is the
  HUD radius).
- **MC-Q (robustness):** as MC-R plus each HUD's assembled q error (`sq`, includes g_ext 0.15 dex, M* and M_HI) and
  each SPARC row's record q error (`hypot(0.30, 0.15)`), drawn per row per draw; re-scan; `f_Q`.
- **MC-F (comparability with RHI_MEASURE):** the fixed-parameter MC at the canonical (q2 = 1e6, n = 32, q1 bisected
  to zero the 105 median), N = 4000, with the HUD q error `hypot(sq, 2*0.06)`.
- Seeds: MC-R 20261209, MC-Q 20261210, MC-F 5. Draw counts fixed here.

## 5. Words (per footing, primary route P = raw W16 at 3 R_HI)

- **PASSES** if the central scan has >= 1 feasible point AND `f_R >= 0.84`.
- **FAILS** if the central scan has 0 feasible points AND `f_R <= 0.16`.
- **UNDECIDED** otherwise.
- Tag **ROBUST** if `f_Q >= 0.50`, else **FRAGILE** (the record's errors alone can remove the pass).
- The same words are printed for the secondary (calibrated) route and for route L; only P carries the lane word.
- A lane PASS does not change the record: G10c stays FAILS until Carl decides. RESULT.md states what a word
  change would need.

## 6. The 8 resolved rows (graded separately, information only, n = 8)

- R8-a: the band-pass scan with the 105 replaced by the 8 resolved HUDs (122966, 219533, 248945, 334315, 749290,
  238764, 749251, 748738) at route P radii; feasible count, best 105-line median; both footings.
- R8-b: the 5 kinematic HUDs in the 105 at the MP2019 bracket ends, R_out = 3 * 8 kpc and 3 * 18 kpc for all 5;
  feasible count at each end; both footings.
- **Agreement (range check):** count how many of the 5 have R_HI,W16 inside [8, 18] kpc. Conversion stated: MP2019's
  outermost contour is 0.88e20 cm^-2 = 0.70 Msun pc^-2 (1 Msun pc^-2 = 1.25e20 atoms cm^-2), so the quoted extent is
  at or slightly beyond the 1 Msun pc^-2 radius; R_HI(1) <= extent. Words: AGREE (all 5 inside), PARTIAL, DISAGREE
  (none inside). No per-object claim is made for any row.

## 7. MUTATE (must fail)

`--mutate` plants R_out = 3 rh (k = 3) into route P's rows. Required: central feasible 0, word FAILS on both footings;
the script exits 1 when the mutant bites, 0 when it does not (a mutant that does not bite is a harness failure).

## 8. Lean certificate

`SMR1.lean` proves the radius arithmetic the lane rests on: q scales as (3 rh / R_out)^2 (so k = 3 returns the record
q exactly and a 0.06 dex radius shift is a 0.12 dex q shift), the W16 diameter-to-radius step, and the word logic of
section 5 evaluated on the lane's printed integers (feasible counts, pass counts out of 300). `SMR1_MUTATE.lean` claims
the opposite word and must fail to compile. Compiled with `lake env lean` in `fable_independent_2026/lean_2026`;
0 sorry; axiom audit at the foot.

## 9. Outputs

`smr1.py` (grader; imports RHI_MEASURE's `rhi_assemble` and copies the scan), `smr1.out`, `numbers.json`,
`rows.csv` (105 rows: R_HI W16, cal, k, q per route), the mutant `smr1_MUTATE.out` / `numbers_MUTATE.json`,
run logs without home paths, `SMR1.lean`, `SMR1_MUTATE.lean`, their `.out`, `RESULT.md`.
