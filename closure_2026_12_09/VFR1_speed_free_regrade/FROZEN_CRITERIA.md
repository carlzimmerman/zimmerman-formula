# VFR1 frozen criteria: do SR_LAW's 13 recovered expressions predict anything without the measured rotation speed?

Lane id VFR1 (checked free 2026-12-09: `git log --all`, `ls`). Opened on Carl's "keep going". It is the follow-up
named in chat on the 2026-12-09 audit, which Carl pasted. Written and committed alone, **before any number with the
speed removed was computed.**

Information only. Adopts nothing, changes no gate word: G10c stays FAILS / FAILS. kappa = 1/2 and 5.41 FITTED.
a0 = c H0 / 5.79 on both footings, never pooled. No network. A survivor would be a description of data, not a theory.

## 0. Inputs (all committed, read-only)

- **Expressions.** The 13 canonical expressions that pass every SR_LAW criterion under the faithful PD1 G10a grade,
  in both grading modes (`audit_2026_12_09/srlaw/actual_pd1_A3b.log`, reproduced byte-identically):
  - r3: 1 expression;
  - r4: 3 expressions;
  - r5: 8 expressions;
  - r6: 1 expression.

  Each uses `lj` (x2) or `lv` (x7). On the alt footing 0 expressions pass, so there is nothing to regrade there; the
  controls still run on alt.
- **Graders.**
  - SR_LAW's own `sr_law_eval.grade()` for A1, A2, A3, A3b, A5, A6, A7, each expression on its own run's split mask
    (`mask_rN.npy`).
  - The audit's faithful PD1 G10a grade (`actual_pd1_A3b.py`'s capture of PD1's 175-galaxy SPARC fit), modes
    "global S" and "local multiplier". G10a passes if rms <= 0.0660 **and** median fitted mass-to-light is in
    [0.5, 0.8], the audit's rule; rms-only is printed beside it.
  - A6 is graded twice: as written, and with SR_LAW erratum E2 fixed (a feature with nonzero variation and width
    < 0.20 dex fails). The word uses the fixed A6.

## 1. The substitutions (the only change to any input)

The measured speed V enters only `lv = log10(V / 10 km/s)` and `lj = log10(V r / kpc km/s)`. Here r is r_h for
HUDs and R_eff for SPARC, unchanged. V is replaced as follows; nothing else moves (D, lgb, lsig, fg, lmb, lr, lreff,
the masks and the expressions' constants stay as they are).

| id | name | V used | role |
|---|---|---|---|
| S0 | MEASURED | as stored | reproduction (K0) |
| S1 | LAW | the law's circular speed from baryons alone, at the radius where V was measured | **primary** |
| S2 | NEWTON | the Newtonian baryonic speed, at the same radius | secondary |

How S1 and S2 are built:

- **HUDs:** `V_law = sqrt(g_N nu(g_N / a0) R_out)` with the row's own point-mass `g_N = G M_b / R_out^2`.
  Identically, `V_law = V_obs 10^(-D/2)` on the row's footing.
- **SPARC (the 153 SR rows and PD1's 22 further galaxies):** `V_law,i = sqrt(gl(gNv_i / a0) a0 R_i)` at the three
  outer tabulated radii, then `np.interp(R_eff, R, V_law)`, exactly as the measured V was interpolated (clamped).
- **S2:** the same with `gl -> y`, i.e. `V_N = sqrt(g_N R)`. This one is the same on both footings.

S1 uses the canonical a0 for the canonical expressions (and the alt a0 in the alt controls).

## 2. Words

**Per expression, per substitution and grading mode:**
- **SURVIVES** if it passes A1, A2, A3, A3b, A4 (faithful PD1), A5, A6 (fixed) and A7.
- **FALLS** otherwise. The failing criteria are listed.

**Lane word, canonical, from S1:**
- **SPEED-FREE SURVIVOR**: at least one of the 13 SURVIVES under S1 in both grading modes.
- **ONE MODE ONLY**: at least one survives under S1 in exactly one mode.
- **NO SURVIVOR WITHOUT MEASURED SPEED**: none survives under S1 in either mode.

**Lane word, alt:** NOTHING TO REGRADE.

S2 is printed beside S1 and does not set the word.

## 3. Controls (all run before the S1 / S2 words are read; a failed control means NO VERDICT)

- **K0 reproduction.** Under S0:
  - SR_LAW's `front_all.csv` values (test AUC, separation, every `after_*` median, `rms_after_sparc`) reproduce
    for all 111 valid expressions to 1e-9;
  - the joint set in both modes is exactly the audit's 13, and 0 on alt.
- **K1 invariance.** Each of the 111 that uses neither x2 nor x7 gives the same F under S0, S1 and S2 (max |dF| = 0).
- **K2 planted circular.** Plant the kinematic identity itself as an expression:
  `F = 2 lv - lr - lgb - log10(nu) + c`. Here c is fixed by units, the HUD row's own definition of D. It must
  pass A7 under S0. Under S1 its HUD values must be 0 to 1e-9, so it must FALL on A7. This proves the substitution
  removes the speed.
- **K3 substitution sanity.**
  - HUD: `V_law = V_obs 10^(-D/2)` to 1e-10 (relative).
  - SPARC: `V_law^2 / R` at the outer radii equals `sparc_row_pred`'s law field `gB` to 1e-10 (relative).
- **MUTATE** (`--mutate`): build V_law with a0 x 10. K3 must report FAIL and the run must print NO VERDICT.

**K-ID** (mechanism, information, not a gate):
- over the 105 HUDs, max |D - D_kin| with `D_kin = 2 lv - lr - lgb - log10(nu) + c`; for SPARC, the rms and the
  correlation of D with D_kin;
- for each of the 13, the correlation r(F, D) on HUDs and on SPARC under S0 and under S1.

## 4. By-hand guess, written before any number

Under S1, **all 13 FALL**, chiefly on A7 (the HUD median stays below the -0.10 line) and on A1 / A2. Under S0,
r(F, D) on the HUDs is >= 0.9 for all 13: the expressions rebuild D from its own definition. S2 gives the same.

## 5. Out of scope (named, not run)

A speed-free symbolic search was never run (SR_LAW erratum E4). Running it would mean:
- PySR on {lmb, lr, lsig, fg};
- `lgb` built the same way for both samples (erratum E3);
- A6 fixed (E2);
- the faithful PD1 G10a grade (E1).

That is a separate lane, opened only on Carl's word.
