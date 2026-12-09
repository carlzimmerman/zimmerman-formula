# PRX1 addendum A1 (2026-12-09): FRD1's sealed FRIDA prediction for G10c, and Carl's G16 kill rule

Written after PRX1 (fb44915e6e) and before any FRIDA II rotation curve is on the record. Like PRX1, this addendum binds only if Carl adopts PRX1 by a dated decision. It adopts nothing and changes no gate word.

## 1. G10c: a sealed prediction for the named decider already exists (FRD1)

PRX1 section 5 says "Existence of more: UNKNOWN WITHOUT A FETCH". The record already holds one:
- **FRD1** (`closure_2026_11_19/FRD1_frida_udg_sealed_prediction/`, committed in 9a210c4ef8) sealed form B's rotation-curve prediction for the 12 FRIDA HI-rich UDGs on 2026-11-19, before any FRIDA rotation curve was public. SEAL.md lists the hashes of PREDICTION.md, the tables, `frd1.py` and `frd1_grade.py`.
- The deep-research report (12-08) dates FRIDA II's kinematics to about 2027 (inferred). It also notes FRIDA has exactly 12 objects, median inclination 43 deg.

Where the two rules differ:

| | PRX1 D10c (section 5) | FRD1 (frozen 11-19) |
|---|---|---|
| objects | resolved 2D HI for >= 12 of HCR1's 105 HUDs | the 12 FRIDA UDGs; **graded set i_HI >= 35 deg (8)**, the other 4 predicted, not graded |
| statistic | `hcr1.py` J corner with measured inclinations and R_t; line -0.10 on the 105-HUD upper 95 % end, and on AGC 114905 | per-galaxy z against the sealed curves; LAW FAILS ON FRIDA if mean > 3 sigma_mean or >= 3 galaxies at z < -3; NO POWER if < 4 graded or the Newton twin also holds; FRAGILE under +-1 sigma inclination shifts |
| LCDM side | R1 + NFW, same run | not in FRD1 |

**Proposed reading (for Carl):** when FRIDA II lands, run both rules unchanged and print them side by side.
- PRX1's D10c sets the G10c word, as PRX1 states.
- FRD1's word is information, unless Carl decides otherwise.
- If FRIDA II's resolved, graded objects (i >= 35 deg) number fewer than 12, PRX1's count line is not met. D10c then reads "no D10c", and FRD1's word stands alone as information.
- Whether 8 graded FRIDA objects may count as D10c is Carl's decision. It belongs with decision 6 of PRX1 section 11 (the minimum count of 12 is PROPOSED).

## 2. G16: Carl's kill rule of 2026-12-09

Carl's decision `CARLS_DECISION_2026-12-09_G16_KILL_NEEDS_A_SURVIVOR.md` (origin dc35f595d0, addendum 24d36c814b), typed verbatim "Only if one survives":
- A G16 kill-only exclusion counts only if at least one comparison model, graded on the same data, cuts and errors, survives the same line.
- If every model is excluded, the set reads NOT DECIDED.
- This applies to PRX1 section 7's outcome table ahead of its rows.

DPS1 (d365ca902d) graded D16(i) on Donlon+2025's 24 new pulsars. Every reading and Newton were excluded, so the set reads NOT DECIDED. The table as written (SHARED FAIL under G16-H and G16-P) is printed beside it in the decision's addendum. The G16-H / G16-P question (may a blind pass give PASSES?) is still open.

kappa = 1/2, 5.41 FITTED.
