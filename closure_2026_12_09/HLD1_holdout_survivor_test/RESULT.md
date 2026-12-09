# HLD1 RESULT: some SRF2 formulas pass the frozen hold-out, but only because of where the mass unit sits; none is physics

Written 2026-12-09. Criteria: `FROZEN_CRITERIA.md`, committed alone before any survivor list was opened (local
92b37711d6). Departures: `DEPARTURES.md` (D1 before any survivor; D2 implementation only, after). Information only.
Adopts nothing, changes no gate word: **G10c stays FAILS / FAILS.** kappa = 1/2 and 5.41 FITTED. Footings never
pooled. No network.

## Verdict in plain words

1. **Frozen word: HOLD-OUT SURVIVOR FOUND / HOLD-OUT SURVIVOR FOUND.** Of SRF2's 212 canonical and 290 alt frozen
   survivors, 34 and 81 pass every hold-out set they can be tested on. The rest (178 and 209) fail.
2. **The test that let them through is thin.** Every one of the 502 formulas reads r_h. The tidal dwarfs and McQuinn's
   faint rotators have no stellar half-light radius on disk, so none can be tested there. Each survivor was judged on
   FRIDA (9 galaxies) and, when it does not need HI, on the 11 Coma UDGs.
   - FRIDA is independent galaxies but the **same ALFALFA HUD catalogue** as the 105. So it can only reject a formula
     that overshoots. It cannot tell "is a HUD" from a law.
   - Every Coma pass is a formula that **does nothing** to Coma. Coma is gas-free, so lms = lmb. That makes F positive
     there, the clip sets it to 0, and the formula never acts.
3. **The ranked winners are artefacts of the mass unit.** With constants as SRF2 fitted them:
   - canonical (E3): `1.09569 - lrh / (lms / lmb)`
   - alt (E1): `1.02779 - lrh lmb / lms`

   Both divide by lms = log10(M* / 1e8 Msun). For FRIDA's stellar masses that is a small number just above zero. Move
   the mass unit and nothing else (`hld1_unitcheck.out`):

   | mass unit moved | FRIDA median D after, canonical | alt |
   |---|---|---|
   | -0.5 dex | -0.346 (no lift at all) | -0.384 |
   | -0.2 dex | +0.402 (overshoot) | +0.305 |
   | 0 | -0.007 | -0.014 |
   | +0.2 dex | -0.254 | -0.292 |
   | +0.5 dex | -0.346 | -0.384 |

   A physical correction cannot depend on whether masses are quoted in 1e8 or 1e7.7 Msun. FRIDA passes only because
   its galaxies sit in the same narrow log-stellar-mass window that SRF2 tuned the zero-crossing to. That is the HUD
   sample's signature, not a law. It agrees with SRF2's own red team: R3 (unit change, constants refit) is 0 of 34 /
   0 of 81 for the hold-out survivors, and R2 (0.05 dex jitter) is 3 of 34 / 3 of 81.
4. **Physics or label.** By the frozen section 7 rule, 22 of 34 and 44 of 81 read LOOKS LIKE PHYSICS. The rest read
   UNCLEAR. The alt winner reads LOOKS LIKE PHYSICS, the canonical winner UNCLEAR. **That rule was fooled, and I say so
   plainly.** Its hold-out ranking test (Spearman >= 0.3) pooled FRIDA (lifted, below the law) with Coma (untouched,
   above it). The pooled correlation mostly records which set a row is in. Inside FRIDA alone it is +0.45 / +0.40, on
   9 galaxies, and the unit test above shows the lift is a zero-crossing in log mass. **In substance: a sample label,
   not physics.**
5. **With gas fraction back in** (SRF2's D1 diagnostic; only the 10 per footing printed in `srf2_main.out` are on
   disk; never sets the word): 0 of 10 canonical and 1 of 10 alt pass. The simplest, `lsigs lmb^2`, fails FRIDA (4
   rows lifted past +1 sigma) and Coma (it lifts the gas-free UDGs that already sit above the law). The one alt pass,
   `lsigs (fg lmb^2)^2`, is again tested on FRIDA alone (Coma: fg = 0, F = 0).
6. **MUT1:** no RESULT on disk when this ran, so there was no MUT1 key to test. Under its own criteria, G10c FAILS for
   every member.

**What the hold-out itself says about the data** (no formula needed): the gas-rich galaxies no fit has touched all
sit below the law. FRIDA is at -0.35 / -0.38, the tidal dwarfs at -0.63 / -0.67, McQuinn's 18 faint rotators at
-0.24 / -0.27. The gas-free diffuse Coma UDGs sit above it, at +0.32 / +0.28. So the shortfall follows the gas, not low
surface density. Coma is lower in surface density than the HUDs and is not below the law. A real mechanism would have
to lift gas-rich systems by about 0.25-0.65 dex, scaled by how far each sits below, and leave gas-free UDGs alone.
SRF2's main search could not express that with fg removed.

**By-hand guess (NONE SURVIVES / NONE SURVIVES): wrong on the frozen word, right on substance.** Survivors got through
because TDG and MCQ were not testable for any r_h formula, and FRIDA shares the HUDs' mass window.

## Numbers

- Hold-out rows and F = 0 residuals: `holdout_rows.csv`, `hld1_controls.out`.
- Controls (both footings ALL PASS, after D1):
  - K0 reproduces every baseline, and HIW1's FRIDA record -0.395 / -0.433.
  - K1 recovers both planted terms (gas fraction, surface density); F = 0 fails on their fake data.
  - K2: the HUD indicator `fg > 0.7 -> F = -0.6` FAILS the hold-out, through FRIDA (6 rows lifted past +1 sigma). This
    is the only set that bites on it.
  - MUTATE (a0 x 10) prints NO VERDICT.
- Parse control K3: every expression reproduces SRF2's `hud_after` (1e-3; 1.5e-3 for the 3-decimal printed D1 lines).
  No parse failures in the final run.
- Per-formula grades: `hld1_main.out`, `holdout_graded.csv`.
  - Fail patterns, canonical: FRIDA pass / Coma fail 82; both fail 49; FRIDA fail / Coma pass 26; FRIDA fail and
    Coma not testable 21; FRIDA pass and Coma not testable 19; both pass 15.
  - Fail patterns, alt: 123 / 49 / 21 / 16 / 40 / 41 in the same order.
  - Mostly, Coma catches the formulas that key on low surface density, and FRIDA catches those that overshoot.
- Ranked winners (frozen rule: more sets tested, then size, then hold-out score):
  - canonical: E3 size 7, score 0.239, FRIDA -0.346 -> -0.007 (2 wrong-way rows).
  - alt: E1 size 7, score 0.196, FRIDA -0.384 -> -0.014 (2 wrong-way rows).
- Lean: `hld1_tally.lean` checks 34 + 178 = 212, 81 + 209 = 290, 212 + 290 = 502. Its false twin (81 + 209 = 291)
  fails to check, as it must.

## What would make this test bite harder (not run; needs data or Carl's go)

- Stellar half-light radii for McQuinn's 18 faint rotators and Lelli's 6 tidal dwarfs. These are gas-rich, below the
  law, and outside the ALFALFA HUD mass window. With r_h on disk, every r_h formula becomes testable on 24 more
  galaxies that do not share the 105's stellar-mass window.
- A search that keeps fg and is graded on this hold-out's direction: lift by gas, never touch gas-free UDGs.

kappa = 1/2 and 5.41 FITTED. Adopts nothing; G10c stays FAILS / FAILS.
