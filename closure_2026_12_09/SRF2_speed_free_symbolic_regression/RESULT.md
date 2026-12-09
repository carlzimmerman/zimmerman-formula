# SRF2 RESULT: a speed-free search finds formulas that pass every frozen line, but none survives a change of units or small input noise

Written 2026-12-09.
- Criteria: `FROZEN_CRITERIA.md`, committed alone first (local 418b651943, origin 92a79b3ef0).
- Departures: `DEPARTURES.md`.
  - D1: written before any grade number.
  - D2: red-team checks R1-R3, written after a partial report showed the first survivors and before the full grid
    finished.
  - D3: information only.
- Lane id: SRF1 was taken, so this lane is SRF2.

Information only. Adopts nothing, changes no gate word: **G10c stays FAILS / FAILS.** kappa = 1/2 and 5.41 FITTED.
Footings never pooled. No network. No hold-out data read (FRIDA T2, the resolved HUDs, AGC 114905 and the other
HLD1 sets were not opened).

## Verdict in plain words

1. **The frozen word is SPEED-FREE SURVIVOR / SPEED-FREE SURVIVOR.** Without the measured speed, with features built
   the same way for both samples, and graded with the faithful PD1 refit, 212 (canonical) and 290 (alt) distinct
   formulas lift the 105 HUDs to the G10c line while SPARC keeps G10a and every other frozen line. None of the 12 label-
   or feature-shuffled null searches finds any. So the survivors are not search noise: the speed-free features really
   do separate the HUDs from SPARC.
2. **None of them is a law. The red team leaves 0 / 0.**
   - Change the unit a mass or a radius is quoted in (±0.5 dex mass, ±0.3 dex radius) and refit the constants:
     **none** survives all four (R3 0 / 0).
   - Jitter the input masses and radii by 0.05 dex, far less than their real errors: only 10 / 8 survive 4 of 5
     draws (R2). The HUD median drops by about 0.03 dex and falls back below -0.10.
   - Every survivor works by keying on where a log feature crosses zero at its round-number unit. A typical case
     is `lms = log10(M*/1e8 Msun)`, which crosses zero right under the HUDs' stellar masses. They sit just across
     the lines they were tuned to.
3. **They would also cost G10b.** Every survivor weakens the phantom in slow galaxies, and that can only raise their
   fitted Upsilon, so G10b's tilt grows (dt >= 0 for all 502).
   - On canonical, 0 of 212 stay inside |t| <= 0.15 (dt median +0.13).
   - On alt, where G10b PASSES, 137 of 290 would flip it.
4. **With gas fraction back in** (diagnostic D1, which never sets the word), the simplest survivors are as short as
   `lsigs * lmb^2`: stellar surface density below 10 Msun/pc^2 at moderate baryonic mass. They fail the same red
   team: 0 / 0. The closest (alt) is `(lsigs + 0.197) exp((lmb/0.991 - 0.199)^2)`, with R2 4/5 and R3 3/4. It fails
   only A7, and only when the mass unit moves by -0.5 dex.

**The by-hand guess (no survivor) was wrong on the frozen word and right on substance.** No robust speed-free
correction exists in this grammar. The HUDs differ from SPARC in surface density, gas fraction and mass, but a
correction keyed to that difference survives neither a change of units nor small input noise.

## Numbers

| | canonical | alt |
|---|---|---|
| members tried (GP surrogate + PySR front) | 920,282 (distinct 861,448) | 912,547 (distinct 852,703) |
| graded in full (distinct expression x entry) | 1,666 | 1,646 |
| **SURVIVE at frozen tolerances** | **212** (E1 42, E2 66, E3 104) | **290** (E1 97, E2 74, E3 119) |
| ladder, diagnostic: would pass at k = 1.5 / 2 / 3 | 756 / 1,026 / 1,187 | 733 / 1,016 / 1,147 |
| matched real grid (E1-3, O2, caps 10 and 20, seed 0) | 17 | 22 |
| null N1 label shuffle, 6 reps: survivors | 0 every rep; best held HUD -0.53 to -0.58 | 0 every rep; -0.54 to -0.61 |
| null N2 feature shuffle, 6 reps: survivors | 0 every rep; -0.48 to -0.56 | 0 every rep; -0.59 to -0.61 |
| surplus (matched minus null mean) | +17 | +22 |
| R1 applied-correction width / R2 jitter / R3 units | 189 / 10 / **0** | 266 / 8 / **0** |
| **RED-TEAM SURVIVORS** | **0** | **0** |
| G10b proxy still inside the line | 0 of 212 | 153 of 290 |
| fg diagnostic (D1): survive / red-team | 68 / 0 | 81 / 0 |

- **Best HUD median with A3b and A4 held:** canonical +0.090, alt +0.098 (both E3, both dividing by `lms`).
- **Lowest G10a rms among A7-reaching formulas:** 0.0558 (canonical), 0.0534 (alt).
- **Where survivors lose under the red team:**
  - R2: mostly A7 (521 / 821 failing grades), then A6 and A4.
  - R3: A7, A2, A1, and 176 / 267 non-finite. A pole moved into the data.
- Full lists:
  - every graded expression: `front_graded.csv`;
  - every survivor with its R1-R3 results: `survivors.csv`;
  - machine-readable survivors for HLD1: `survivors_<footing>.json`;
  - outputs: `srf2_main.out`, `srf2_redteam.out`, `srf2_redteam_dfg.out`, `srf2_stage3.out`.

**Stage 3** ran on the five frozen survivors passing the most red-team checks, since there was no red-team survivor.
- G10b proxy: all five move outside, dt +0.06 to +0.11 on alt.
- G10d: unchanged where F = 0 for the ellipticals. A formula that uses lq cannot be evaluated without gas (NOT
  COMPUTABLE). The direction is fixed in any case: the entries only weaken the phantom, so any F < 0 pushes G10d's
  D further above the line.
- G1, G3, G4, G5, G9 cannot be broken (1 <= nu' <= nu everywhere). G6 moves toward Newton.

## Controls (all PASS before any search number)

| control | result |
|---|---|
| leak test | 8 like-for-like features, L1 AUC 0.981. L2 flagged a HUD-only tight combination. It is a shared identity: Wang's R_HI makes lsig/2 + lq a function of fg in both samples, flat near HUD fg. The frozen rule dropped lsigs and fg; the search ran on {lmb, lms, lrh, lsig, lgk, lq} (AUC 0.977). Not LEAK-LIMITED. |
| K0 | F = 0 gives HUD -0.6466 / -0.6862 and PD1 rms 0.05627 / 0.05583. SR_LAW's 13 through this lane's E1 grader match VFR1's local-multiplier rms to 0.0. |
| K1 | planted -0.6 sigmoid in lsig recovered: r = 0.990, HUD median -0.002 / -0.003 |
| K2 | the same plant under feature shuffle: r = 0.000 (not recovered) |
| MUTATE | a0 x 10: K0 fails (HUD -1.116, rms 0.254) -> NO VERDICT, as required |
| Lean | `SRF2.lean` exit 0 (entry sums, words, red-team bounds, null sums, surplus x 6). `SRF2_MUTATE.lean` exit 1 (false count against the real word). |

## Caveats

- R3 refits the constants with a 300-step hill-climb, not a global refit. A stronger refit might rescue a few
  formulas whose zero-point can be absorbed by a constant. The closest fg-diagnostic case shows that this is
  possible in principle.
- R1-R3 were written after the first survivors were seen (D2). The frozen word does not depend on them. The plain-words
  verdict does, and says so.
- The PySR leg's member count is its printed fronts only.
- The G10b number is a proxy: PD1's fit reproduces QX11's t (+0.170 / +0.090) at F = 0, and the dt is added to it.
- The hold-out test of these survivors on independent galaxies belongs to lane HLD1.

## Files

- Code: `srf2_core.py`, `srf2.py` (leak, controls, MUTATE, search, nulls, fg diagnostic, report), `srf2_pysr.py`,
  `srf2_redteam.py`, `srf2_redteam_dfg.py`, `srf2_stage3.py`, `srf2_lean.py`.
- Run order:
  ```
  srf2.py leak -> controls -> --mutate -> search 8 -> nulls 8 -> dfg 8; srf2_pysr.py; srf2.py report;
  srf2_redteam.py 10; srf2_redteam_dfg.py 10; srf2_stage3.py; srf2_lean.py
  ```
- `work/` (per-run parts and member hashes, 32 MB) is not committed. The report rebuilds from it.
