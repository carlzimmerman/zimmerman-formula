# FMC6 frozen criteria: which form C galaxy layouts survive KiDS lensing around host-free lenses?

- **Committed alone,** before any script of this lane and before any number it forms.
- **The ask.** The owner wrote "swing them both bro we need closure" in this session's chat on 2026-12-05. The two
  version-1 lanes (FMC4, the law on a constraint-defined clock; FMC5, the keep-out keys) are running in the lead
  session. This lane does not duplicate them. It sets the data line their layouts must meet.
- **POST HOC, not blind.** HFG1 (origin 8e3fb67737) graded form B's rule-6 layout on these data. Programme: form C
  (owner decision b3f427e8c7).
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B stays adopted. The cold field is a field, never a particle.
  No download. Adopts nothing.

## 1. The layouts (cumulative mass around a lens of baryonic mass M_b, in units of M_b, x = r / r_M)

Each layout replaces the rule-6 layout M3 in ISO1's harness. It is used for the lenses and for the neighbours alike.
Everything else is unchanged: corners, bins, the counted-once rule for neighbours inside r_ta (FBR1 A2), the two-halo
option and the host term.

**Layout pieces:**
- **The law's phantom.** Mph(x) = sqrt(1/4 + x^2) - 1/2, the law's own halo for a point mass (`E.Mph`), carried out to
  x_c.
  - "U" (uncompensated): beyond x_c the phantom's enclosed mass stays at Mph(x_c).
  - "Cp" (compensated): beyond x_c it is 0, with a negative shell at x_c.
- **The cold field.** It is absent inside x_ex. Outside, it follows the reference cumulative
  C_R(x) = X m_nfw(min(x, x_ta) / x_s) / m_t, from the same rule-6 node as ISO1 (variant c).
  - "piled": the excluded cold mass sits in a shell at x_ex, so cold(x) = C_R(x) for x >= x_ex.
  - "removed": it leaves the region, so cold(x) = C_R(x) - C_R(x_ex) for x >= x_ex. This is the bracket.
- **Total:** M3(r) = M_b [1 + phantom(x) + cold(x)].

**The grid:**

| piece | options |
|---|---|
| x_c | x_set (R_3), x_ta (r_ta), or none (the law everywhere, U only) |
| compensation | U or Cp at x_set and x_ta |
| x_ex | x_set, x_ta, 100 (100 r_M), or none (no cold field at all) |

That gives 5 x 4 = 20 layouts, with "piled" as primary. "removed" is reported for x_ex in {x_set, x_ta, 100}.

**The reference row** is the rule-6 layout itself (E.M3, mode 1), which HFG1 graded.

## 2. Data, covariance and grade (HFG1's own form, unchanged)

- **Data:** HF230, the 40,667 host-free lenses. D = kappa_b x ESD_rec. The covariance is B21's correlation matrix with
  the 50-patch jackknife variances. KSY1's staging sums and profile() are copied verbatim, as in HFG1.
- **Model:** ISO1's build for HF230 (`sls1_nb.npz`), with the CENTRAL corner (R6cX's settings) and the FAVOURABLE
  corner from corner_set.
- **Grade:** KRR1's, per group.

## 3. Words (per footing)

**Per layout:**
- **SURVIVES THE OUTER GROUPS** if the CENTRAL corner passes both G1M (0.5-1.1 Mpc) and G3M (1.3-2.7 Mpc), that is
  |A - 1| <= 2 sigma in each. Otherwise **FAILS AT G1M**, **AT G3M** or **AT BOTH**.
- The full G11a grade (PASSES / NOT DECIDED / FAILS, with the chi^2) is reported beside it.

**Lane word:**
- **KiDS ADMITS THESE FORM C LAYOUTS: <list>** if any primary layout survives on both footings.
- **ONLY ON ONE FOOTING: <list>** if survivors exist on one footing only.
- **NO FORM C LAYOUT IN THE GRID SURVIVES KiDS** otherwise.

## 4. Checks (any failure means NO VERDICT, with the would-be words printed)

| check | what it must show |
|---|---|
| KA-ref | the reference row, rule 6's layout through this lane's layout hook, reproduces HFG1's CENTRAL G1M and G3M log A on HF230 (own form) to 1e-9, both footings |
| KA-HF | HFG1's data vector and covariance are rebuilt identically: HF230's KSY1-form chi^2 equals ksy1.json's to 1e-9 |
| KA-layout | the layout hook's cumulative mass at x -> 0 is 1 (baryons only), and at large x equals the stated limit for 3 layouts, to 1e-12 |
| Twin T-zero | the layout "no phantom, no cold field" (baryons only) must FAIL AT BOTH outer groups (bites) |
| Twin T-ref | the reference row must read as HFG1 found: survives the outer groups, and the full G11a grade FAILS |

## 5. Outputs and review

- **Outputs:** `fmc6.py` -> `fmc6.out` / `fmc6.json`, log `run_fmc6.txt`, `DEPARTURES.md`, `RESULT.md`.
- **Review.** An independent Opus subagent, at medium effort.
- **Compute:** one process at nice 17. The machine is shared with the lead session's FMC3 / FMC4 / FMC5 runs.
