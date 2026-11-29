# RGE1 FROZEN CRITERIA: the Euclid lens rows (scorecard 39, 40, 41) re-graded with the adopted rule 6

2026-11-29. Committed alone, after INVENTORY.md and before any script or number of this lane. Never edited; an
amendment is a new dated file. TEST lane, not blind: the committed readings of every gate were read first (INVENTORY
section 3). It adopts nothing, relabels nothing and changes no scorecard word. Footings canonical / alt, side by side,
never pooled. Cold dark energy is a gravitating field component, never a particle. Kappa = 1/2 and the share 5.41
are FITTED. No outcome here says the data favour the framework or the standard model.

## 0. Question

Each of rows 39, 40 and 41 was graded with the law's own halo as the form's mass inside the Einstein radius (or the
lane's aperture). Under rule 6 as adopted on 2026-11-29 the form's layout is the law only inside R_3. With the form's
mass taken from the adopted layout, in each lane's own convention and through each lane's own code and gate rule,
does each gate that the scorecard quotes as the row's current reading keep its word?

## 1. The adopted layout in each lane's convention

Per lens, per footing, at the baryon mass M_b = 10^b x M_cat at which the lane's solve is evaluated (b relative to
the catalogue mass as the lane holds it; in the in-mask lanes this is the physical mass the solve needs, so the
layout is the same in the EUC17 route and the EUC18 route):

- **Slow lenses (primary: s_model < 1).** M_form(r) = M_lane(r) + M_b D(r / r_M), where M_lane is the lane's own
  law-S mass (extended Sersic stars, the law uncapped) and D(x) = M3(x) - Mph(x): M3 from XJ1's
  `profile_E(footing, log10 M_b, z_l, "k3")` (the prefix of `xj1_lens3.py` up to its boundary marker, executed
  read-only as RSC1 does), Mph the uncapped point-mass law, r_M = sqrt(G M_b / a0_layout). D = 0 inside
  min(R_3, x_t r_M); beyond r_ta M3 is constant (the layout puts no mass beyond the turnaround radius). The projected
  addition inside R_E is M_b P[D](R_E / r_M), P the cylinder projector of RSC1 (`projector`) taken to the lane's
  r_max = 10^6 kpc.
- **Fast lenses (s_model >= 1).** Rule 6 keeps the reference layout at every radius: M_form = the lane's extended
  Sersic stars, Newtonian (no law), plus M_b times the reference cold mass `CRf` of `profile_E(..., 0.0)` (share X,
  constant beyond r_ta), projected inside R_E.
- **Membership** is fixed per lens and footing from LNJ1 as EUC20 reran it at the in-mask mass
  (`closure_2026_11_14/EUC20_mask_mass_grade_b_reread/runs/lnj1/primary/lnj1_per_lens.csv`, s_model_can / s_model_alt
  >= 1; 108 / 22 lenses). A lens not in that file is slow. Membership is not re-solved with the boost.
- The law part keeps each lane's own a0 (alt 1.132e-10 in the EUC lanes); the layout uses XJ1's (alt 1.1312e-10).
  Applied to law S only. Law B outputs are left as the lanes computed them and carry no word here.
- **Implementation.** `E.build` of EUC1 is wrapped so each engine it builds knows each lens's z_l and id; the engine's
  `M2D` adds the term above (slow) or returns the fast-branch mass (fast). P[D] / u0^2 and the fast-branch reference
  projection are tabulated over (log10 M_b 8.5 to 14.3, z 0 to 3.0, log10 u0) and interpolated; outside the table the
  lookup is clamped (only bisection steps far from the root reach it). Engines built directly, not through
  `E.build` (the SLACS checks, `Lens2`, `GasEngine`), keep the law.
- **Reported, no word:** "all slow" (every lens on the third-caustic layout, no fast branch) and the split of the
  slow change into the part inside r_ta and the part beyond it (the lanes' uncapped law beyond r_ta, which the
  layout does not have).

## 2. Gates, each with its own lane's rule (law S)

| id | row | gate (current reading on the scorecard) | route | word rule |
|---|---|---|---|---|
| G1 | 39 | EUC17 R1: f25 on P (3,192 grade A), source at infinity, in-mask mass | EUC17's `euc17.py --A2` run unmodified with the wrapped engine, outputs redirected | EUC1: CEILING BROKEN if f25_lo >= 0.25; CEILING HOLDS if f25_hi <= 0.10; else NO VERDICT |
| G2 | 39 | EUC17 R3: EUC1-F gate, median boost on EUC16's 11 certified lenses | EUC16's `reading` recipe (photo-z, catalogue mass, certified z_s from `euc16_sources.csv`) through the wrapped engine, plus EUC17's log10 f; EUC17's `E.stats` (default seed) and `word_gate` | LENS GATE HOLDS if b_med_hi <= 0.15; LENS GATE FAILS if b_med_lo >= 0.25; else NO VERDICT (N >= 10) |
| G3 | 39 | EUC18 Q1 (EUC13-P gate) and Q2 (f25 statistic), drawn source redshifts, in-mask mass | EUC13's `euc13.py` run unmodified, EUC1's loader wrapped as EUC18's driver does (lm - log10 f), plus the wrapped engine; outputs to this lane's `runs/` | EUC13's own gate block (`gate[footing]["word"]`, `["f25_word"]`) |
| G4 | 40 | EUC17 R2: f25 on W_B (124 grade B, theta_E >= 1.7"), source at infinity | as G1 | EUC4: WIDE LENSES BREAK THE CEILING if f25_lo >= 0.25; NOT CONFIRMED if f25_hi <= 0.10; else NO VERDICT (N >= 30) |
| G5 | 40 | EUC20 G1: EUC4's secondary bin (292 grade B, 1.3 to 1.7"), in-mask; complement bin reported | EUC20's `euc20_bins.py` run unmodified with the wrapped engine, outputs redirected | EUC4's |
| G6 | 40 | EUC18's wide-lens shortfall (316 lenses, theta_E >= 1.7", source at infinity, B = 1, in-mask) | a read-only copy of `share()` of `euc18_collect.py` through the wrapped engine | reading, no word: median share not supplied, median excess mass, fraction needing more |
| G7 | 40 | EUC20's LNJ1 rerun: NO SWITCH, FRAGILE / NO SWITCH, FRAGILE | partial (section 4) | bound |
| G8 | 41 | EUC21 Y1: ONLY A CUSP IS LEFT (B30, B100 EXCLUDED; G2 NO POWER); EXR1, EXR2 post hoc EXCLUDED | not re-run (section 4) | bound |

Labels per gate and footing: the gate's word with the adopted layout against the committed word, **READING
UNCHANGED** or **READING CHANGED**; then **FRAGILE** if any bracket of section 3 gives a word different from the
adopted primary word, else **ROBUST**. A gate whose known answer (section 5) fails is **NOT EVALUABLE** and prints no
label. A wordless reading reports numbers only. A bound reads **BOUND: CANNOT CHANGE THE READING** or **BOUND: COULD
CHANGE THE READING**. Per row: **ROW READING UNCHANGED UNDER THE ADOPTED RULE** if every gate of the row is READING
UNCHANGED or BOUND: CANNOT CHANGE THE READING, **ROW READING CHANGED UNDER THE ADOPTED RULE** if any is READING
CHANGED, else **ROW READING OPEN**; FRAGILE added if any gate of the row is FRAGILE. These are this lane's words, not
scorecard words.

## 3. Brackets

- **Mm / Mp:** the layout's baryon mass (the M_b in `profile_E`, the scale r_M and the factor M_b in front of D and
  of the reference) lower / higher by 0.3 dex, while the stars the law acts on stay as the lane has them. Both run
  for G1, G2, G4, G5, G6, G3.
- **The lanes' own, where cheap:** EUC17's F1a to F5 (its script runs them in every call) for G1, G4, G2 (F1a, F1b,
  F2, F3a, F3b through EUC17's `logf`); EUC20's F1a, F1b for G5; EUC18's F1b (the bracket that made Q2 alt FRAGILE)
  for G3. EUC18's F1a is not run (it moved no word). G6: F1a, F1b.
- Membership is not bracketed.

## 4. The two bounds

- **G7, LNJ1.** Why not a re-run: LNJ1 codes its own engine, and its question is rule 6's switch itself, which it
  graded with the reference above v*. The adopted layout changes only the slow lenses' mass. Bound: for every slow
  lens of EUC20's file, the class "above the band" (logM_obs_inf > log of the law at 1.78 M_star) is recomputed with
  the adopted layout's change at that mass (stars on the common scale, z_l, R_E from theta_E in EUC1's cosmology). If
  no lens changes class, every statistic of LNJ1's gate is unchanged: BOUND: CANNOT CHANGE THE READING. Otherwise
  the fractions above the band below and above v* are reported and the bound reads COULD CHANGE if the difference
  f(s >= 1) - f(s < 1) moves by more than 0.02 in the direction of the 0.10 line (EUC20's committed upper points are
  not re-derived here).
- **G8, the gas lanes.** Why not a re-run: ESZ1 builds its gas bodies with its own engines, not through `E.build`;
  the layout's baryon mass would include the gas body the lane solves for; and each ESZ1 run needs about 2.6 GB
  (EUC21R), above this lane's 2.5 GB cap. Bound: on the 316 wide lenses, at EUC21's least setting (source at
  infinity, stars 0.10 dex above the in-mask Salpeter mass), q = |sum of the adopted layout's added projected mass|
  / sum of the mass still missing (positive parts), taken as the largest over layout masses of stars x 10^0.1,
  10^0.3, 10^0.7, 10^1.0, 10^1.3 (gas included). The Compton-y prediction is taken to move by at most a factor
  (1 +- 2q), the X-ray prediction by (1 +- 2q)^2. Words: B30 and B100 EXCLUDED (measured + 2 sigma < least
  predicted) and G2 NO POWER (least predicted < 3 sigma) are recomputed at both ends from EUC21's committed least
  predictions (21.6 / 18.6, 98.2 / 82.2, 1.21 / 1.07; measured 3.83 +- 1.47) and EXR1's (141.7 / 121.3 against
  measured + 2 sigma 5.89) and EXR2's (26.0 / 22.3 against 7.0 / 6.9 as 27 / 31 % of it). Part C (wide lenses against
  controls) matches on stellar mass and stacks maps; the form's mass does not enter it, so it is untouched.

## 5. Known answers (each must pass, or the gates it covers print no label)

- **KA1, KA2, KA3: RSC1's own** (R_3 99 +- 1 kpc and R_fold 186 +- 1 kpc for the Milky Way; mass ratios against
  `xj1_mw.out`'s lines within 0.01; projector on a cut isothermal sphere within 1e-3).
- **KA4: RSC1's lens numbers.** In RSC1's convention (point baryons, capped law, both to r_ta, all lenses slow, LNJ1's
  committed `lnj1_per_lens.csv`), this lane's route through D reproduces RSC1's printed largest change, median
  absolute change, signed range and count above 0.02 dex, for all lenses and for theta_E >= 1.7", on both footings,
  within 2e-4 dex (counts exactly).
- **KA5: tables.** On 400 random (lens, b) points per footing and branch, the tabulated addition agrees with a direct
  `projector` call within 1e-4 of the lane's law-S projected mass (slow), or 1e-3 relative (fast).
- **KA6: law mode reproduces each lane** (the wrapper installed, layout term set to zero, fast branch off):
  G1 / G4 EUC17's A2 R1 and R2 law-S statistics and words equal `euc17_A2_results.json` (points 1e-9, bounds 0.01);
  G5 EUC20's check H0 passes and its secondary and complement law-S statistics equal `euc20_bins_results.json`;
  G3 the gate block and members of EUC13 equal EUC18's `runs/primary/euc13_results.json` to 1e-9 (and F1b's to
  `runs/F1b`); G2 the 11 recomputed boosts equal `euc16_sources.csv`'s b_S columns within 6e-5 and the corrected
  b_med equals EUC17's +0.192 / +0.174 within 5e-4; G6 the shares equal EUC18's (0.294 / 0.258, excess 1.98e11 /
  1.75e11 Msun) within 1 % relative. EUC17's K4 needs inputs that may be absent here; its pass or fail is reported
  and does not count.
- **KA7: SI hand check.** For one slow and one fast lens, the wrapped engine's projected mass is recomputed by an
  independent route (scipy `quad` on the projection of the total enclosed mass, in SI units) within 1e-3.

**Wrong twin** (`--mutate`, outputs suffixed `_MUTATE`): the sign of D is flipped. KA4 must fail and the run must
print no label and exit non-zero. If the twin passes KA4, the lane is NOT EVALUABLE.

## 6. Priors (written before any number)

- The change for slow lenses: median Delta log10 M_form inside R_E between -0.003 and +0.004 dex (the cut of the
  uncapped law beyond r_ta works against the junction's gain that RSC1 found); boosts move by at most 0.01 dex for
  95 % of lenses. Fast lenses: boosts rise by about +0.02 to +0.05 dex (LNJ1: the reference gives about 0.02 dex less
  than the law inside R_E).
- Words: READING UNCHANGED on every gate and footing, P ~ 0.9 each. G3 Q2 alt stays FRAGILE (F1b already flipped it;
  P ~ 0.8). G2 stays NO VERDICT (P ~ 0.97). G7 and G8: BOUND: CANNOT CHANGE THE READING (P ~ 0.9 / 0.97).
- Rows: ROW READING UNCHANGED UNDER THE ADOPTED RULE for 39, 40, 41 (P ~ 0.8, 0.85, 0.95), with FRAGILE on 39 from
  Q2 alt.

## 7. Compute and files

`nice -n 19 python3 -I -B`, one process, peak memory under 2.5 GB, no downloads. Data from
`_external_data/euclid_dr1_eclipse` (EUC1's frozen hashes) and `_external_data/euc10_published_source_z/lit`. Scripts
and outputs in this folder only; source lanes' files are imported or executed read-only, and every write they make
is redirected here. The table cache (if written) is not committed. No home paths, user names or e-mail addresses in
any file.
