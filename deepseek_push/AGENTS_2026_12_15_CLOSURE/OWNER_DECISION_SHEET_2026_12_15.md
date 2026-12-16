# CARL DECISION SHEET — THE OPEN ROWS (2026-12-15)

Information only; a draft for Carl, not a decision. Nothing here moves a word until Carl dates a
decision or a criterion is committed before its number. kappa = 1/2, 5.41 and L* FITTED; footings
never pooled. Board: 10 PASS / 5 FAILS / 2 NOT DECIDED (`FINAL_CLOSURE_2026_12_12.md` §48).

## 1. G13a — the one row with a signature ready

**Stands today: FAILS** — Z +4.408 / +4.074 (canonical; f* 0.034, KiDS-1000 shear, the record's
gas normalisation GS4 +0.005, h cells 0.672 / 0.686). Registered cell (PRX1 §1): ZN4's G-OUT-M3
Z with only the shear profile and its covariance replaced; PASSES if |Z| <= 2 in both h cells.

**The miss is the gas normalisation.** Three independent readings agree, the record's row is the
outlier:
| reading | value (dex) | source |
|---|---|---|
| raw eRASS1 photons, APEC | **+0.094 +- 0.006** | RAW13b |
| 5 X-COP profiles | **+0.099** (rms 0.031) | `g13a_gas_check_xcop12.py`, 2026-12-14 |
| the 2 profile-read X-COP rows inside GS4 | **+0.122** | GS4 row audit |
| the record's GS4 value | **+0.005** | median of 33 single-aperture slope-converted rows (rms 0.116) |

**What adopting the raw-gas normalisation gives** (ZN4 sweep, `G13A_LEGACY_RAWGAS`, commit
4f23f72eb0; alt within 0.003):
| shear | f* | Z h 0.672 / h 0.686 | word |
|---|---|---|---|
| KiDS-1000 (the frozen stack) | 0.034 | +2.069 / +1.852 | **FAILS by 0.069** |
| KiDS-1000 | 0.0615 | +1.733 / +1.534 | PASS |
| **KiDS-Legacy (KLC1)** | 0.034 | **+1.256 / +1.546** | **PASS** |
| **KiDS-Legacy** | 0.0615 | **+0.910 / +1.283** | **PASS** |
- PRX1 §1 names a deeper KiDS release (for example KiDS-Legacy) as an acceptable D13-B.
- The Legacy PASS is FRAGILE on one item: ARF x1.1 at f* 0.034 gives +1.855 / **+2.001** (0.001
  over the line); the other four fragility items stay under. On KiDS-1000 the word stays FAILS.

**A dated decision would say (draft text, not yet a decision):**
> Date. Adopt for G13a the raw eRASS1 gas normalisation of RAW13b (AtomDB 3.1.3 APEC,
> F = [1.406047524129914, 1.2941958414499861, 1.241652307592411], s = 2.825) in place of GS4's
> catalogue median +0.005; re-register the G13a cell on the KiDS-Legacy shear stack (KLC1) as
> D13-B (named in PRX1 §1 as an acceptable deeper-KiDS release) and re-grade with ZN4's grader.

Signed, the re-registered cell reads **G13a PASSES** (Z +1.256 / +1.546 at f* 0.034, both
footings). Not signed, G13a stays FAILS.

Options on the table, in order of what the record supports:
1. **Sign the two-part act** (raw gas + Legacy shear) → G13a PASSES, FRAGILE at 0.001.
2. **Sign raw gas only** with the frozen KiDS-1000 shear → FAILS by 0.069 at f* 0.034 (PASS at
   f* 0.0615). Not a PASS word.
3. **No signature** → G13a stays FAILS.

## 2. G0b — nothing to sign; the postulate is declared

POSTULATE-P is certified (`QW17_ONE_SHOT`, criteria d5b8a17aa7; 61 theorems, 0 sorry, twins 8/8
rejected): the window is P = tau* (210.1824 +- 5.7172 canonical / 242.2951 +- 6.5919 alt);
A = Q_req/P = 0.01692958116 / 0.01853029632 (2.720%). **Word: POSTULATE-DECLARED; G0b's gate word
stays FAILS—POSTULATED.** The only route to a gate word is a derivation lane (the theta sector
has no period functional, QW15) or an owner re-registration.

## 3. G11a — already decided; no signature turns it

The authorised by Carl's decision G11A-V2 re-registration reads **FAIL** at its own TABLE reading (1 of 4
conjuncts; `QW17_ONE_SHOT_results.json`, criteria d5b8a17aa7). The universal ceiling
A/F 0.780043 < m_min 0.836789 / 0.787286 is a conservation-type NO-GO. Doors open: D11a from a
survey team (raw ESD 0.08-2.7 Mpc, isolated lenses, post-KiDS-1000), or an additive-form
re-registration (KLG1's F1 would pass; a new criterion, not a computation).

## 4. G2 / G15 / G16 — the decisions bind only when the data land

- **G2:** FAILS standing (no D15). The choice G2-K (keep FAILS) vs G2-R (retire as
  data-contradicted) applies only if D15 reads LAW_FIRST_EXCLUDED.
- **G15:** NOT DECIDED; D15 = the DR5 wide-binary label; DR5 not before end-2030. Today
  sigma_b 0.0629 / 0.0572 > the needed 0.0538 / 0.0639 (canonical floor sigma_sys(b) 0.0412 >
  0.0269).
- **G16:** NOT DECIDED (no D16). The choice G16-H (table as written) vs G16-P (a record equation
  fixes the round shape first) matters only when a D16 round reading arrives.

## 5. G10c — the one list that needs clicks

`closure_2026_12_10/RAW_CUBE2_17a210_huds/NRAO_REQUESTS_FOR_CARL.md`: 40 restore requests
(VLA 17A-210), 10 HUD targets — AGC 198596, 229110, 248937, 122966, 238764, 248945, 334315,
748738, 749251, 749290. Each is a `Request Data` click at data.nrao.edu (Calibrated Measurement
Set, other options default); the restore is ~2x the listed raw-SDM size. A 12th resolved HUD is
necessary but not sufficient: the 105-HUD upper-95% end must reach -0.10 (today -0.285 / -0.323).

## 6. The one non-gate lead (QW27, 2026-12-15)

QW19–QW27: the satellite-quiescence residual (s_q, z +33.39) survives finder, aperture, central
split, phase space, structure covariates (QW26) and local environment (QW27: Model E s_E +0.0543
z +14.63; F10 z +9.0, F11 z +10.1). It moves no gate word; it is the record's B2 second-argument
programme.

---
Not a decision. Grounded in: PRX1 §1 (`closure_2026_12_08/PRX1_open_row_preregistration`),
G13A_LEGACY_RAWGAS (4f23f72eb0), G13A_GAS_ADJUDICATION (1cff57387a), QW17_ONE_SHOT (d5b8a17aa7),
NRAO_REQUESTS_FOR_CARL.md, FINAL_CLOSURE §48 (eff3776eca), QW27_LOCAL_DENSITY (dbb86d6fd4 /
4b78fc5b03).
