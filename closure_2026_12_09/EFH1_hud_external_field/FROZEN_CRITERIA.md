# EFH1 FROZEN CRITERIA (2026-12-09): can an external field remove the HUD deficit (G10c)?

Written and committed alone, before any EFH1 code is run or any EFH1 number is computed. TEST lane, not blind (the
author has read LAW2, RAW10, RHC1, EFR1, EFR1R and EFC1). Adopts nothing; changes no gate word (that is Carl's
decision). kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 = 9.3603e-11) / alt (1.1312e-10), never pooled. Cold
dark energy is a gravitating field component, never a particle.

Carl's decision, 2026-12-09: lane opened, after RHC1. (Label edited 2026-12-09 under the standing no-quote rule; no criterion changed.)

## 0. A correction to the lane's premise, stated before any number

The brief says form B "already has an external-field effect". **The adopted form does not.** EFR1 (closure_2026_11_19,
RESULT, "What the action forces") records that form B removed the EFE by counting the halo as charge, quoting PAPER72:
"There is no external field effect". FORM_B_SIX_RULES.md (2026-11-29) has no EFE rule. Carl's 11-12 actual-field
convention fixes how a field is put INTO a kernel solve (the Milky Way's e_N); it does not add an EFE to form B.

What this lane grades is therefore **form B's law plus the EFE its action's static limit forces**: exact AQUAL with
mu(x) = x / (1 + x) (the same law as g^2 / (a0 + g) = g_N in the isolated spherical case) in a uniform external field.
This is EFR1's rule R1. EFR1 already found that R1 BREAKS row 35 (MW ultra-faints, bright M31 dwarfs) and row 37 (Coma
UDGs) by 0.5-1.3 dex. That cost is quoted beside every word here; this lane does not re-grade it.

## 1. Samples (all on disk; no network in steps 0-1)

| id | rows | source |
|---|---|---|
| S_HUD | the 91 raw HUD rows | `RAW10_g10c_raw_hi/raw10_table.csv` (kind = hud) |
| S_FRIDA | FRIDA rows | `LAW2_first_principles_search/law2_core.py` build(), group FRIDA |
| S_114905 | AGC 114905: RAW10 optical row, RHC1 Gault cube, RHC1 C+D cube (K0 row) | RAW10 table / LAW2 build; `RHC1_resolved_hud_kinematics/rhc1_table.csv` + RESULT |
| S_RHC1 | the 9 resolved HUDs passing RHC1 quality | `rhc1_table.csv`, columns Delta_*_v1 and DeltaN_v1 |
| S_SPARC | SPARC R5 rows (last three points) | LAW2 build, group SPARC |

Per row and footing: Delta_law (record value), Delta_N = log10(g_obs / g_N), and y = g_N / a0 at the graded radius,
from y = 1 / ((nu - 1/2)^2 - 1/4) with nu = 10^(Delta_N - Delta_law) where the table gives both deltas, else from the
table's g_N directly. Delta is in g (acceleration) dex, as the record grades it.

## 2. Step 0: the bound (cheap kill test, no data beyond the disk)

**The bound.** In AQUAL / QUMOND with the simple mu, a uniform external field lowers the internal field toward g_N and
never below it. So with any field, Delta_EFE lies between Delta_law (no field) and Delta_N (infinite field).

Per row and footing:
1. reachable(-0.10) = [Delta_N >= -0.10]; reachable(0) = [Delta_N >= 0].
2. Removable fraction of the deficit to zero: f = min(1, (Delta_N - Delta_law) / (-Delta_law)) for Delta_law < 0.
3. **x_need(L)**, the total (actual) external field in a0 units that brings the row to L = -0.10 and to L = 0, from the
   **exact AQUAL + EFE solve**: EFR1's imported solver (`doors_push_2026_10_22/D10_native_Lstar/d10_solver.py`,
   Solver2D, Lam = 0, read only). The row is stood in by a Plummer sphere whose Newtonian field at r* = 4 a equals the
   row's y. The suppression factor is S(y, x_e) = g_mono(x_e) / g_mono(isolated) at r*, the angle-averaged (monopole)
   radial field, as EFR1 used it. Delta_EFE = Delta_law - log10 S. S is tabulated on y in geomspace(1e-3, 3, 13) x x_e
   in {0} U geomspace(1e-3, 30, 25) on each footing (S depends on y and x_e only) and interpolated bilinearly in
   (log y, log x_e); x_need by bisection on the interpolant. Unreachable rows get x_need = inf.
4. Cross-check (not used for any word): the algebraic QUMOND estimate g_int = < |nu(|g_N + e_N|)(g_N + e_N) -
   nu(e_N) e_N| > over directions, with e_N nu(e_N) = x_e. Reported beside the exact value.

**What field environments give (the reference).** On disk, the record's own 2M++ estimator file
`prep_2026/wallaby_firing/gext_wallaby_237.csv` (Chae's estimator; 237 WALLABY field galaxies at 16-80+ Mpc). Use
the larger estimate, eN_maxclu_can936 (canonical) / eN_maxclu_alt113 (alt), over all 237 rows. Two readings, both
reported (Carl's 11-12 memo: say which reading, give each):
- (A) actual field: x_e = e;
- (B) baryons-only Newtonian source: x_e = e nu(e) (the most generous reading: a Newtonian baryonic field boosted by the
  law).
Also quoted: EFR1's Local Group field dwarfs, actual field about 0.013 a0.
Ref_p95 = the 95th percentile of reading (B); Ref_max = its maximum.

**Kill rule, per footing.** The word is **NO (bound)**, and the lane stops after writing it, if BOTH hold on S_HUD:
- K-a: median over S_HUD of x_need(-0.10) > 3 x Ref_p95 (unreachable rows count as inf in the median);
- K-b: the fraction of S_HUD rows with x_need(-0.10) <= Ref_max is below 0.5.
Otherwise the word is **ROOM**, and step 1 follows (list catalogs, URLs and sizes; ask Carl for a typed GO; fetch
nothing).

Reported beside the word, setting nothing: the same numbers on S_FRIDA, S_114905, S_RHC1; the SPARC like-for-like
shift (S_SPARC median Delta with every row given the median S_HUD x_need(-0.10), against its no-field median).

## 3. Steps 1-2 (only if step 0 says ROOM, and step 2 only after Carl's typed GO)

As the brief: per-galaxy fields for HUDs AND SPARC with one method; G10c (raw rows, FRIDA, RHC1 cubes) and G10a (PD1
faithful, Upsilon refit) with the SAME field method; G10b tilt and G10d checked. Words per footing: **EFE CLOSES G10c**
(median Delta >= -0.10 with SPARC passing G10a); **MOVES** (with the dex shift); **NO**. Any further detail of step 2 is
frozen in an amendment committed alone before any field value is read.

## 4. Controls

- **K0.** (i) Delta_law recomputed from raw10_table.csv reproduces RAW10's medians -0.507 / -0.545 to 0.001.
  (ii) The solver at x_e = 0 (isolated) reproduces the algebraic law at r* to <= 0.005 dex on every tabulated y.
  (iii) S(y, x_e -> 0) -> 1 to <= 0.005 dex at x_e = 1e-3 for y >= 1e-2.
- **K1, planted EFE galaxy.** For 6 synthetic rows (y in {0.01, 0.03, 0.1}, planted x_e in {0.1, 1.0}) set g_obs from a
  direct (not tabulated) solve; the inversion recovers x_e within 0.05 dex.
- **MUTATE.** Reference fields x 1000: the kill rule must then read ROOM on both footings (the gate can say room).
- **Lean certificate.** Every printed median / fraction against its threshold by `decide`; the MUTATE file flips a
  word and exits 1.

## 5. By-hand guess (before any computation)

HUD rows sit near y ~ 0.02-0.05 at the graded radius with Delta_law ~ -0.5 and Delta_N ~ +0.1 to +0.3. Reaching -0.10
needs the internal boost cut by about 0.4 dex in g, i.e. an effective nu of about 2.5 instead of 6-8, which in the
quasi-Newtonian regime needs nu(e_N) ~ 2.5, e_N ~ 0.25, an actual field near 0.6 a0. The reference gives actual fields
of order 0.004 (reading A) to 0.06 (reading B) a0. Guess: x_need median 0.3-1 a0, 5-100 times Ref_p95, almost no
HUD reachable at Ref_max. **Guess word: NO (bound), both footings.** AGC 114905 sits at Newton (Delta_N ~ -0.04 to
0): reachable at -0.10 only with a field of several a0. AGC 248937 (RHC1, Delta_N -0.60) is unreachable by any field.
A uniform field that does this would put SPARC's outer dwarfs well above the law (+0.3 dex or more).

## 6. Rules

Peak RSS under 4 GB; disk watchdog (pause below 15 GB free, resume above 20 GB). No git gc. No home paths, user names or
emails. Explicit-path commits; history never rewritten. Departures go in DEPARTURES.md, committed before the number they
touch is read where possible, and said openly where not.
