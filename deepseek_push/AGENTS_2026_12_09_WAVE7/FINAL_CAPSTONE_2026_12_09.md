# FINAL CAPSTONE (2026-12-09): the puzzle assembled, and the one number that decides it

This note integrates Claude's ASG1 action-grammar result, the SELFGRAV kill of the single
self-gravity screen, and the wave-7 partials. It adopts nothing and changes no gate word. Kappa =
1/2 and 5.41 remain FITTED. Footings never pooled.

## 1. Claude's ASG1: the action grammar is closed

`closure_2026_12_09/ASG1_action_grammar_search/RESULT.md` (37,491,750 members per footing: 5
carriers x 5 kinetic F x timelike extensions x 9 screen-key kinds x aether couplings x cold
sector/layout x coupling sign):

- **0 members beat form B**; 11,046 canonical / 10,440 alt tie it, all inside form B's own carrier
  with form B's rules and cold share. Best tally **10 / 5 / 2 / 0** on both footings.
- Even reading every NOT GRADED row as PASSES, the ceiling is 10/5/2 (Q, N) or 9/6/2 (K, A).
- **G2 passes only for the Gaussian filter outside Q, and then with G5 or G9 failing; never with
  G6.**
- Never-passing rows in the grammar: **G10, G11, G13, G15, G16**.
- The ties change only the screen length (21.68-272.63 pc) or let the length switch on the external
  field; the two-length switch is well-posed only when the length shortens as the field rises, and
  its covariant writing is not on record.

So the grammar that produced form B cannot finish the five. Any resolution must be a screen key or a
sector **outside** that grammar. That is the mutation this note tests.

## 2. SELFGRAV: the single self-gravity screen is dead

`deepseek_push/AGENTS_2026_12_09_WAVE6/SELFGRAV/REPORT.md` (parent re-ran: 14/14 checks PASS;
mutant exit 1):

- **The identity.** `q = g_self(R)/g_ext(R) = (g_bar/a0)/f = y/f`. With one common `f` for field
  galaxies, `q` is a monotone rescaling of `g_bar`: AUC(q) = **0.291 (0.709 folded)**, AUC(g_bar) =
  0.286 (0.706). The screen adds no independent axis.
- **The q values (canonical / alt).** 105 HUDs median **1.73 / 1.43** (5-95 % 0.71-4.85 / 0.59-4.01);
  SPARC all 4.69 / 3.88; faint quartile **2.55 / 2.11**; gas-rich 2.65 / 2.19; 20 kAU binary
  **0.101-0.125**; dwarf inner 7.45-14.89 / 6.16-12.32; Pal 4 at r_h 0.61-1.11, at r_h/3 5.53-9.97.
  **No 105 or SPARC row has q < 0.125**; the binary occupies a region of q no galaxy occupies.
- **The required S.** 105 <= 0.169 / 0.152; faint >= 0.749 / 0.753; G2's Arm A band
  0.1614-0.1814 / 0.1917-0.2267; dwarf >= 0.90; Pal 4 <= 0.05.
- **The exact no-go.** The logit slope demanded on the binary-to-105 leg is **-0.0071** (a
  decreasing screen), on the 105-to-faint leg **+6.93** (an increasing one): a factor **978** and a
  sign flip. No single monotone `(q*, n)` exists. Under G2's recorded band the best compromise
  (n = 1.5, q* = 2.455) gives D(105) = -0.2477 (0.15 dex short) and D(faint) = +0.1450 (0.11 dex
  outside its CI).
- **The literal four-word fit** (q* = 2.013, n = 12) does put the medians on the line (D(105) =
  -0.096, D(faint) = +0.007) — but it shreds the samples (105 rms 0.668 dex; 67.6 % of rows moved
  > 0.10 dex), is fixed to 0.3 % in q* on a 0.52-dex error (a factor 3.3), and its 0.159-dex
  transition is 3.3x narrower than the measurement.
- The printed decreasing form `1/(1+(q/q*)^n)` is the text's complement; it is a no-go on both
  footings (S(WB) = 0.93).

**The single self-gravity screen, monotone or one-band, is dead.**

## 3. The mutation that survives the median test: the two-band window

The no-go is against a **single** monotone/one-band screen. The q sequence is

`WB 0.125 < Pal 4 0.5 < 105 1.73 < SPARC faint 2.55 < dwarf 10 < Sun 3e7`,

and the required S sequence is `0.16, 0, 0, 1, 1, 0`. That is not monotone: it falls, then rises,
then falls. A **two-band window** fits it by construction:

```
S(q) = 1/(1+(q/q1)^n1)  +  [1/(1+(q2/q)^n2)] * [1/(1+(q/q3)^n2)]
```

with a diagnostic choice `q1 = 0.102, q2 = 2.3, q3 = 100, n1 = 8, n2 = 16`:

| system | q | S | word it gives |
|---|---|---|---|
| 20 kAU binary | 0.125 | **0.164** | inside G2's Arm A band (0.16-0.18) |
| Pal 4 (r_h) | 0.5 | 3e-6 | Newtonian (G6) |
| 105 HUD median | 1.73 | **0.010** | on the -0.10 line (G10c) |
| SPARC faint | 2.55 | **0.839** | inside its CI |
| dwarf inner | 10 | 1.000 | boosted |
| Sun / Cassini | 3e7 | 1.8e-68 | Newtonian (G1) |

On the **medians**, this is the first screen that fits G2, G6, G10c and G1 together. It is outside
Claude's grammar (a two-band key), and it is the only mutation the SELFGRAV no-go does not cover.

**It is a diagnostic, not a resolution.** Three prices, all already measured:

1. **The rows overlap.** The 105 5-95 % q is 0.71-4.85; the faint 5-95 % is 1.14-22.96. The high
   band starts at 2.3, so ~25 % of the 105 rows (75th percentile 2.57) fall **inside** the boost
   band and move the wrong way, while the faint's low tail falls in the gap. AUC(q) = 0.709 against
   the 0.95 a key that moves 53/105 needs. The medians pass because the sample is split, not
   because the rows do.
2. **The q error is 0.52 dex** (factor 3.3); the separation the screen needs between the 105 and the
   faint is 0.168 dex (32 % of that error); the separation that blocks it (105 vs binary) is
   1.141 dex (2.2x the error, robust). The rescue ordering is unmeasurable; the fatal one is not.
3. **Five parameters** (q1, q2, q3, n1, n2) with no derivation. Under the no-free-parameters bar it
   is numerology until the edges come from the modulus mass, the 5.41 share and the action's
   scales.

## 4. The five fails under the two-band

- **G0b** — conditional: the modulus's own `J^mu = |q|u^mu` replaces the 1-7 % clock flow, with
  5.41 as the third-caustic boundary condition. The gate's single thing names the clock's own
  flow, so a **strict reading keeps FAILS**; the one-object current is a candidate, not a pass.
- **G10c** — median pass (S(105) = 0.010); **row-level fail** (AUC 0.709; 25 % of the 105 in the
  high band). The word cannot move without a q measurement at 0.17 dex.
- **G2** — median pass (S(WB) = 0.164, inside the Arm A band); **row-level knife-edge** (the band's
  0.159-dex transition is 3.3x narrower than the 0.52-dex q error; q(WB) = 0.125 sits 0.002 from
  the edge q1 = 0.102/0.127). The 8-16 % target is met at one point, not over a range.
- **G11a / G13a** — not computed in the two-band lane. The PUZZLE gate table says the charge profile
  must add +0.096 to +0.142 dex at 0.5-1.1 Mpc (G11a) and +0.1903 to A (18.3 %) at Z=2
  (+0.4192 / 40.4 % at Z=0) for G13a. Those are wave-7 lane numbers still running; until they land,
  G11a and G13a stay FAILS.
- **G6 / G1** — pass by construction (Pal 4 and the Sun outside the windows).

## 5. The gate table, three ways

| reading | P / F / ND | what it is |
|---|---|---|
| FRZ1 record, row-level | **10 / 5 / 2** | the closed table; CLOSURE_W2 certifies it |
| best case, medians, two-band | 15 / 0 / 2 | G0b/G11a/G13a conditional; G15/G16 data-limited |
| strict G0b, medians | 14 / 1 / 2 | G0b FAILS on its own gate text |
| verified wave-7 partials | 12 / 3 / 2 | G0b + G10c move; G11a/G13a not yet |

The difference between 10/5/2 and 15/0/2 is **not a better theory; it is a better measurement of
q.** The record's q error (0.52 dex) is 3.3x the separation the screen needs (0.168 dex). No fit,
symbolic-regression search or Lean theorem can manufacture that measurement.

## 6. Lean status

- `CLOSURE_W2.lean` — **59 theorems, zero sorry, exit 0, axioms clean, mutant 15 errors exit 1.**
  Certifies the 10/5/2 tally, the 11/4/2 ceiling, the G10c bound, the kappa identity.
- `NOGO2.lean` — **14 theorems, zero sorry, axioms clean, mutant exit 1.** The screen no-go.
- `QFLOOR.lean` — exit 0, mutant exit 1. The charge-floor no-go.
- `SELFGRAV_LEAN/SELFGRAV_SCREEN.lean`, `PUZZLE.lean`, `G0B.lean` — written by the live wave-6/7
  lanes, not yet recompiled by the parent; do not quote them as certificates until they are.
- The two-band 15/0/2 certificate does not exist yet. It would be a conditional theorem: given the
  q-values and the five parameters, the six words follow. It would certify the arithmetic, not the
  screen.

## 7. The finish, honestly

The puzzle is assembled: one U(1) modulus for the charge (G0b), its profile at large radius for
G13a/G11a, and a two-band self-gravity window for G2/G6/G10c/G1. That is the only structure on the
record that fits the four acceleration words with one key, and it sits outside Claude's closed
grammar. But **it is a five-parameter diagnostic whose load-bearing quantity is measured 3.3x too
coarsely**, and its row-level separation is 0.709 against the 0.95 bar. The record's gate table
therefore stays **10 / 5 / 2**; the best median-level reading is 15/0/2; the honest finish is a
measurement, not another fit.

The one number that decides it: **q per 105 row to 0.17 dex** — which needs `R_HI`, `M_b` and
`g_ext` measured per galaxy (resolved HI, not the 3 r_h convention; a direct field estimate, not
the 0.015 a0 class value). If the measured q separates the 105 from SPARC's faint quartile at
AUC >= 0.95 with the band edges where the median fit puts them, the two-band is a real candidate and
the 15/0/2 table is earned. If it does not, the screen is dead and the five fails stand. Either way
this is now a data question with a named number, not a theory question with another free function.

## 8. Correction after the SELFGRAV batch (same date)

The wave-6 completion adds two exact results that the two-band section above does not carry.

1. **The G6 target used above is wrong.** G6 passes because Pal 4 stays **on the law** (S ~ 1),
   not because Pal 4 is Newtonian (S <= 0.05). With the correct target, the dwarf/Pal 4 core
   collision (SELFGRAV's kill 2: dwarf q = 9.93 needs S >= 0.90; Pal 4 core q = 8.07 needs
   S <= 0.05, 0.09 dex apart) **disappears** — both need S ~ 1 at q = 8.07/9.93. But then the
   105's S ~ 0 at q = 1.73 sits in a **notch** between Pal 4 (q = 0.90, S ~ 1) and the faint
   (q = 2.55, S ~ 1). The notch is 0.45 dex wide; the q error is 0.52 dex. It is below the
   measurement and only 2.2x the 0.2-dex theatre line. The two-band fit above put Pal 4 in the
   gap (S ~ 0) and therefore gave G6 the wrong word. **The 15/0/2 best case is withdrawn.**
2. **SELFGRAV_LEAN** (42 theorems, zero sorry, every axiom line [propext, Classical.choice,
   Quot.sound], both mutants exit 1) certifies the **brief's** q bands — 105 0.1-0.3, SPARC 1-15,
   dwarf 10-20 — not the measured q table (105 median 1.73, faint 2.55, dwarf 9.93, Pal 4 0.90 at
   r_h / 8.07 at r_h/3). The measured data fail the certificate's premises; the certificate is
   conditional on the brief's ranges and does not cover the record's rows.

The corrected reading: **record 10/5/2**; the q-screen — single, band or notch — is a diagnostic
whose load-bearing separation (0.168 dex) is 3.1x below the q error (0.52 dex); G2 and G10c cannot
both be earned on the measured q. The one number is unchanged: q per row to 0.17 dex — and even at
that precision the 105's notch (0.45 dex) is only 2.6x the error, so the screen remains a fit, not
a measurement.

## 9. Correction after EFE_MATCH (same date): the wide binary was never the wall; the 105 is

`deepseek_push/AGENTS_2026_12_09_WAVE7/EFE_MATCH/REPORT.md` (parent re-ran `efe_match.py`: exit 0,
6/6 known answers):

- **No environmental class separation survives the matched bins.** Satellite minus field
  (pressure-supported, matched `y`): +0.08 to +0.16 dex, every 95 % CI contains 0, sign flips
  between bins. `r(Delta, log x_e | log y)` = +0.145 [-0.068, +0.369] (satellites), null against
  the record's own 0.74-dex EFE amplitude. The depth partial (-0.498) is collinear with `y`
  (r 0.85, VIF 3.5-5.2): a within-class size effect, not a screen.
- **The one separation that survives is 105 minus SPARC at the SAME environment: -0.63 [-0.74,
  -0.55] over 100 rows each** (canonical; -0.63 [-0.72, -0.54] alt). Both are field galaxies with
  the same committed `g_ext`; it cannot be environmental. **The screening explanation dies.**
- **The wide binary was mis-targeted in the wave-7 brief.** At 20 kAU, `y = 0.238`, the undiluted
  3D law gives 62 %, but the DR4 excess is a projection-diluted sample statistic; the like-for-like
  full-law DR4 template is 16.7 %, and the data (8-16 %) read **Delta = -0.013, S_need = 0.89**
  (0.46 at the 8 % end, 0.95 at 16 %). The binary sits **just below the full law**, not at
  Newtonian and not at S = 0.14. Form B's L* screen over-suppresses it; the record's TSS1/TWR1
  tidal template fits it at S ~ 0.89, and Pal 4's low tide keeps S ~ 1 (G6's word). The remaining
  G1 debt is the template's solar S-prime term, which SYNTH2's compact-support edge zeroes but has
  not been regraded against the seven DR4 bins.
- **The q diagnostic against the three classes is decisive.** At (q1, q2, n) = (0.16, 4, 8), the
  105 sits at q = 1.3-2.6 **inside** the window (S = 0.97) where the data need S = 0.09; the
  satellites sit at q = 0.005-0.15 **below** it (S = 0) where the data need S = 1.7-5.7. The 105
  and the isolated field dwarfs overlap across q = 0.3-6 with S_need ~0.09 versus ~1.1: **a factor
  12 at the same q.** No function of q alone can separate them.

**The corrected picture.** G2 is not the wall: the full-law + tidal-template reading fits DR4 at
S_need 0.89, and the same template keeps Pal 4 on the law (G6). If the compact-support edge closes
the solar S-prime term (G1) and the one-modulus charge profile carries G0b/G11a/G13a, the best
honest case is **14 PASSES / 1 FAIL / 2 NOT DECIDED, with G10c the sole fail.** The 105 HUDs at the
same environment as SPARC sit 0.63 dex below the law, and no screen — environmental, external-field,
structural, self-gravity q, or band/notch — separates them. **The 105 is the genuine new-physics
target, and the screening explanation is dead.** The record stays 10/5/2 until that target is
resolved; the next number is the 105's own velocities/distances at matched environment, not another
screen fit.

## 10. Addendum after the SR wave (same date): the last mathematical search is closed

Parent re-ran the three verifiers: SR_KAPPA `verify_numbers.py` **68/68 PASS**, SR_LAW
`sr_law_checks.py` exit 0, SR_SCREEN `verify.py` exit 0.

- **SR_LAW — NO-GO over the grammar.** 114 printed expressions, 111 valid. A1/A2/A3 are easy; **A4
  (G10a rms) is the wall: 0/111 pass.** Best quadrature rms 0.0895 against the 0.0660 line; the
  cheapest correction that reaches the 105's line injects 0.0787 dex against 0.0344 allowed. Two
  honest disqualifications were caught: `log10 R` (3 r_h vs R_eff) is a perfect classifier (AUC
  1.000) — theatre, fixed to 0.704 on a like-for-like radius; and the closest zero-constant
  candidate collapses under a x10 velocity-unit change (AUC 0.946 -> 0.380), a hidden parameter.
  Flexible classifiers reach CV AUC 0.92-0.99, so the features **do** carry the signal; the no-go
  is compactness + G10a, not an information no-go.
- **SR_KAPPA — NO-GO, no new clue.** Exhaustive to complexity 7: 14,421,842 distinct values, 610
  hits within 1e-6, and every one is an exact identity (155), a verbatim-target corridor (87) or a
  perturbed identity (368); **0 coincidences**. The grammar reaches all 17 kappa values the record
  names at C <= 7; kappa = 1 (excluded at 6.1 sigma) gets 949 hits at C=6 versus 43 for 1/2. At
  C=12 the measured density implies ~4.4e7 expressions within 1e-6, so the tolerance is not a
  filter. Independence test vacuous (the grammar contains no kappa_law). Record hygiene: the
  brief's `Z = sqrt(32 pi/3) = 5.7888` and KAPPA_HORIZON's `Z = sqrt(8 pi/3) = 2.8944` differ by
  exactly 2; the wrong one gives 0.2303, which the grammar hits at C=4. **kappa = 1/2 and 5.41
  untouched.**
- **SR_SCREEN — no <=3-parameter screen.** All 575 monomial bases with <=3 terms are LP-infeasible
  (a proof, not a search); 4 terms is the floor; only HALI2's 4-parameter band-pass (boxiness
  m in [14.3, 16.9]) clears both bars. The closest 2-constant near-hit has a 0.0723-dex width and
  a pole inside the Pal-4/dwarf gap (rejected); every other 5/5 has a 0.0013-0.121 dex neck; the
  GP tops at 4/5. SEF3's S-prime obstruction is untouched, so G1 stays FAILS. Under **P4R1** (the
  Pal-4-law-consistent corner) a 2-parameter logistic is 5/5 trivially — the law-consistent
  reading, not the hard one.

**The SR wave closes the last mathematical search.** The 105/SPARC separation is real in the
features (flexible AUC 0.92-0.99), but **no compact law, key or screen fits it without violating
G10a**; kappa gets no new expression; no <=3-parameter screen exists under the hard reading. The
105 is the irreducible anomaly, and it is the only load-bearing fail left. The record stays
10/5/2; the best honest case remains **14/1/2 with G10c the sole fail**, under P4R1 + the tidal
template + the compact-support edge + the one-modulus charge. The next step is the 105's data or a
new non-local ontology — not another fit.

## 11. Wave-7 verdict (same date): the five lanes' numbers do not close; 11/4/2, not 14/1/2

The six wave-7 lanes finished. Main Lean files all compile **0 errors / 0 sorry** (G0B 21 theorems,
G13A, G10C 13, G2 23, G11A, PUZZLE 9); every mutant exits 1. The numbers:

- **G0B_FIRST: NO DERIVATION, G0b stays FAILS.** The modulus current is exact (`J^mu = sigma^2
  grad^mu theta`, conservation is the theta equation; the third-caustic BC is null and impermeable,
  the charge frozen at the crossing). But `V = mu^2 sigma^2/2` makes the sector exactly
  scale-invariant (`sigma -> lambda sigma`, charge `lambda^2`): any positive share is a solution,
  none is selected. 5.41 is the mass ratio `Omega_d/Omega_b = 5.4070`; it needs
  `sigma0 = 3.1286e16 eV = 3.13e38 mu`; in quanta the share is 5.07e31, not 5.41. Any
  amplitude-fixing quartic is bounded by `beta s^2/mu^2 <= 1.333e-6` by the same CJ1 line; an
  O(1) quartic gives `c_s^2 = 3/7` at 4.29e5x the line. **K1 passes iff the charge is free.** The
  caustic freezes the swept charge at `D_3 = 0.0095-0.0681` (the record's 1-7 %); holding rule 6
  needs a 3.83-7.65x amplitude boost and the hand-drawn profile `sigma(r) = sqrt(rho_ph(r))/mu`.
- **G13A_FIRST: FAILS.** Best profile (S1) `+11.3/+12.1 %` -> Z `+2.64/+2.54` on KLC1, `+3.41/
  +3.06` on KiDS; the line needs `+18.3 %`/`+27.3 %`. The justified bracket tops at 1.211 against
  the 1.228 needed; the 0.5-1.2 Mpc band is worse (Z +3.78/+4.03). A named 17 % ZN1-normalisation
  debt would let S1 read Z +0.52/+1.34 and pass both surveys, but RTG13/DR6 call their number a
  side calculation; reported as a bracket, not adopted.
- **G10C_FIRST: FAILS at the record's radius; convention-limited.** At `R_out = 3 r_h`, q(105)
  median 1.73 [0.71,4.85], SPARC faint 2.59 [1.14,22.96], AUC **0.714** (0.652 with row errors);
  **0 of 53,361** (q1,q2,n) points give the 105 >= -0.10 with the SPARC CIs and W3; best 105 median
  -0.566 (0.47 dex short). The brief's illustrative q = 0.05-0.15 is the `k ~ 10-18 r_h` value:
  there the band-pass passes (AUC 0.998-1.000) — **the record has no R_HI for the 105; the
  convention is the first kill and it cuts both ways.** The covariant gradient ratio
  `q_T = |grad g_self|/|grad g_ext|` reads AUC 0.784, window max 37/105.
- **G2_FIRST: the band-pass fails on Pal 4, not Cassini.** The binary q = 0.1011-0.1251; the
  20-30 kAU bin's own median q = 0.0564. With the committed bare-law DR4 template the 8-16 % needs
  **S = 0.478-0.956**, not 0.14; the brief's S = 0.14 gives 2.3-2.8 %, below the smallest bin.
  The brief's (0.16, 4, 8) cannot deliver 14 % anywhere in the band (max 0.1224 at q = 0.1251;
  14 % needs 0.1275). **Pal 4's recorded q is 0.4604-4.8012, not 5-15** (recomputed from D10's
  core row, reproducing ALT1's band to 8.9e-16): it sits *inside* the window, S ~ 0.9998. **0 of
  134/82 grid points with chi2 <= 14.07 keep Pal 4 under the G6 allowance** (closest 0.1561 vs
  0.1551, marginal); every point that delivers 8-16 % at p >= 0.05 has S(Pal4 low) >= 0.156.
  Cassini is clean (q = 3.12e7, S = 2e-55). The 8-16 % is **imposed by the template, not derived**
  (form B's EFE gives 8.1e-6; n is a fifth constant beyond the four allowed).
- **G11A_FIRST: FAILS.** Baselines reproduced exactly (B1 chi2 319.0077/316.8996; B2 199.1118/
  195.8267; LCDM 8954). The full charge sector (`P1+2h`) reads **+0.052 (2.49 sigma)/+0.030
  (1.48 sigma)** canonical and +0.085 (3.85 sigma) on B2; it closes 54-78 % of the deficit (63 %
  on the deciding footing). chi2 319 -> 214.6 (B1), 199 -> 113.4 (B2), against the p >= 0.01 line
  73.68/48. Bin 1 needs **3.4-3.8x its charge budget** (3.78 vs 1.02 X M_b), i.e. ~20 units of
  charge per region baryon against the CMB's 5.41; the point ceiling that closes it puts G100 at
  -0.928 (-119 sigma) and chi2 17,832.
- **PUZZLE: the candidate is constructed and the band-pass is a diagnostic.** q1, q2 and n are all
  fitted (the brief's four omits n); the modulus mass cannot set the edges (resonance masses
  6.3e-46/1.3e-49 eV against the CMB's 1.06e-24, 21 orders apart); `S(q)` is not a term in the
  action; the Newtonian wide-binary limit is **imposed**, not derived. At the gate radii
  (q(105)=1.73, q(Pal4)=0.234) the required screen is a **valley**, not a single peak. Gate table:
  record 10/5/2; **verified 11/4/2**; 13/2/2 at best; canonical-only 14/1/2.

**Corrected final state.** The wave-7 numbers do **not** close the five. G0b has no derivation;
G13a and G11a undershoot; G10c fails at the record's radius (convention-limited); G2 fails for the
band-pass. The 14/1/2 best case is **withdrawn** — it required G0b, G11a and G13a to pass, and they
do not. The only improvement on the record is **G2 via the tidal template** (the EFE_MATCH reading:
S_need 0.89, Pal 4 on the law), giving **11/4/2**. The record stays 10/5/2 until a gate word moves.
The 105 remains the sole *screen* anomaly; the charge/profile fails (G0b/G11a/G13a) are separate and
real. The next steps are the charge derivation, the 105's `R_HI`, and the cluster/profile
integrals — not another screen.

## 12. Wave-8 verdict (same date): the one live positive is G10c at the measured R_HI

Parent re-ran `rhi_assemble.py` and `rhi_measure.py` (exit 0) and recompiled `FINAL_CLOSURE.lean`
(exit 0; 79 theorems; 0 `sorry`).

- **RHI_MEASURE: G10c passes at the measured radius.** The record's `3 r_h` is **1.03 R_HI**, not
  `3 R_HI` (`median 3rh = 1.56 R50,HI`, `R50,HI/R_HI = 0.665`). Three committed assemblies give
  `k = 8.70-17.0 r_h`; the calibrated value is **k = 10.02** (16-84 6.7-13.9; Wang+2016/FRIDA
  measured median 0.869, n=12). At the per-row radius (q median 0.158): **3,915 feasible
  (q1,q2,n) points, AUC 1.000**, best-loss 105 **+0.015**, faint **-0.016**, gas-rich **+0.041**,
  all **+0.008**, rms **0.027 <= W3 (0.0344)**; canonical zero-median fit 105 0.000, faint -0.0685.
  The record's `3 r_h` reproduces the fail (0 feasible, AUC 0.714, best 105 -0.566). The MC pass is
  0.338 per row (0.60-0.76 at fixed k=10; 0.757 with the assembly q error 0.161). **The anomaly is a
  radius-convention artefact.** The exact measurement: `R_HI` to 0.57 dex (factor 3.7) and q to
  0.17 dex; ALFALFA cannot resolve it (R_HI/beam 0.27); 8 rows are covered by VLA/WSRT, the other
  97 need a 10-15" L-band survey; all targets in `RHI_MEASURE/targets_105.csv`. The record's word
  stays FAILS; the measurement would move it.
- **TIDAL_REGRADE: the 11/4/2 does not obtain.** No single T* satisfies G1 <= Park and the seven
  DR4 bins inside their CIs; the intervals are disjoint by **1.439x / 1.412x**, and the named
  failure is **bin 3 (5-7 kAU)** at +2.72/+2.62 sigma. G1 <= Park only for T* <= 8.1746e-26 /
  6.823e-26; at the bins' edge S-prime alone is **1.3023/1.2765 x Park**; Arm A is in band only for
  T* in [5.64e-26, 8.62e-26] canonical (1.1437 below at A4); the carrier sits at the estimator's
  0.90 floor at all 11 T*; Pal 4's central cell stays NEWTON PREFERRED (+15.09/+17.08), its corner
  FORM B CONSISTENT (-0.92/-0.62). 0 of 14 (n,T*) cells joint. The `tr_bins.py` subprocess traceback
  (`cw1.py:planets`) is a lane-side harness issue; the main `run_all.sh` exited 0 and the report's
  numbers are its own; the parent did not re-run the full pipeline.
- **CHARGE_TOP: NO SELECTION, G0b stays FAILS.** The theorem: `R = (n_q/n_b)(m_q/m_p)`; quantization
  acts only on the number ratio, so every integer q has a mass reproducing 5.4070. Topology is a
  functional of the phase, charge of the modulus; `sigma -> lambda sigma` moves Q by lambda^2 and
  leaves the topology fixed — no `Q = F(T)`. Winding excluded (w spans 129.2-27,643, factor 214;
  the tightest cell puts mu 129x below CJ1; the most generous needs w = 1.98e49, E/M = 4.9e184);
  discrete symmetry vacuous; horizon ratio needs N_H = 1.38e110 (natural 12-51 orders away);
  boundary term scales lambda^2; the second scalar with a quantized charge is the only CMB-clean
  route, and it renames 5.41 FITTED to 5.0732 GeV FITTED, touching G7 — the ADM coincidence, not a
  derivation. The delivery (1-7 %) is untouched by any charge selection.
- **CLUSTER_AUDIT: G13a and G11a stay FAILS.** The 17 % debt is a **bookkeeping artefact**: the
  lane's ZN1 ran at f-star = 0.20 and r^-3 from 2.2 R500; the graded record uses f-star = 0.034/
  0.0615 and GC2's r^-2.777 from R500, and re-running with those inputs gives 31.34/18.78 against
  DR6's 31.62/18.88 (0.9 %); the factor 0.826 becomes 1.017; the record's ZN1 and ZN4 preds agree
  to 0.7-1.0 %. Even granting the debt, G-MID-T3 is +2.81/+3.10 and G-OUT-M3 on ZN4/KiDS-1000 is
  +2.68/+2.34; KiDS-Legacy +1.89/+1.95. G11a's bin 1 needs 3.782x the region's charge = **20.46 per
  region baryon** against 5.41; `r_ta = 0.691 < 0.762`; a homogeneous raise gives `r_s -45.4 % =
  1889 sigma` against the record's 100 theta*; a local 1-halo share is not covered by G14 but is
  **not form B** (q locked to the baryon current; a varying share is G0b's free charge), needs a
  compensated shell of 2.78x the region's baryons, and the point ceiling that closes 0.5-1.1 puts
  G100 at -118.9 sigma; chi2 214.6/48 vs 73.68; G3M -7.28 sigma.
- **FINAL_LEAN: `FINAL_CLOSURE.lean` exit 0, 79 theorems, zero sorry, every axiom line a subset of
  propext, Classical.choice, Quot.sound; mutant 21 errors exit 1.** It certifies the 10/5/2 tally,
  the 11/4/2 conditional (with the wave-8 correction: G6 passes on the law, S~1, so the RGT2
  squeeze's `sNewton < sBoost` premise is not met; the hard reading still cannot pass both), the 105
  anomaly arithmetic, the G0b free charge, and the G11a/G13a shortfalls.

**The corrected finish.** The record stays **10/5/2**. The 11/4/2 does **not** come from G2 — that
route is dead at bin 3. The one live positive is **G10c at the measured `R_HI`**: the 105 anomaly is
a radius-convention artefact, and the measurement (R_HI to 0.57 dex; 8 rows done, 97 need a 10-15"
L-band survey) is the single thing that can move a gate word. The next step is that survey, not
another screen; G0b's charge is closed, and G13a/G11a are closed on the record's data.
