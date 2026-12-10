# RVL1 — rival theories on all 17 gates, like for like (2026-12-09)

**Carl's words (typed in chat, relayed):** "Yes, grade them". Spec: FROZEN_CRITERIA.md (committed alone first, origin
223766d586). Departures D0-D4 in DEPARTURES.md. **Adopts nothing; changes no gate word; form B stays the record.**
kappa = 1/2 and 5.41 FITTED where form B is quoted. Footings never pooled: every rival word below is the same on both
footings. No network.

## 1. Verdict

**No rival beats form B (10 / 5 / 2) or MUT1's 11 / 4 / 2 member, on the letter tally or on the neutral tally.** The
same holds against MUT2's action, which after its erratum is also 11 / 4 / 2 / 0.

- No rival has as many passes as form B. The best is fuzzy dark matter, which reads exactly as LCDM updated by LFX1:
  8 / 4 / 1 / 4.
- Several rivals **TRADE**: fewer passes and fewer fails. Their fewer fails come from rows they do not grade or do not
  predict, not from rows they pass.
- **G10c, the HI-rich ultra-diffuse discs, fails for every theory graded.** Superfluid DM, SIDM, fuzzy DM, MOG and
  emergent gravity all fail it, as do form B and LCDM. On the measured rows nothing has a mechanism for it.
- **G13a, the outer cluster shear, is where the rivals do better than form B.** MOG passes it, and so do emergent gravity
  (under Brouwer's lensing assumption) and the dark-matter rivals (through LCDM's halo, FRAGILE). Form B fails it.
- **G11a, KiDS outer lensing, fails for every theory.** Emergent gravity comes closest of any model the record has
  graded: CENTRAL chi2 131 against form B's 199 and LCDM's 8954. It fails only at 1.3-2.7 Mpc, where it over-predicts by
  0.18 dex.
- **Superfluid dark matter was already ruled out by the record** (QX28, QXA1, LSF1; D2). The card adds two things:
  - BK / BFK's published phonon law **passes G10a** (SPARC rms 0.0553), about as well as form B (0.0560 exact field,
    0.0541 algebraic);
  - it **fails G10c** at -0.52 dex, as form B does.

## 2. Tallies (identical on both footings)

Letter tally: P / F / ND / NG / NP over all 17 rows. Neutral tally: the 13 rows left after removing the four gates
written in form B's language (G0 via G0b, form B's own derivation; G2 and G15, Arm A's boost; G7, no particle).

| theory | letter P / F / ND / NG / NP | neutral | vs form B (letter / neutral) | vs MUT1 11/4/2 (letter / neutral) | fitted here / published constants |
|---|---|---|---|---|---|
| form B (record) | 10 / 5 / 2 / 0 / 0 | 9 / 3 / 1 / 0 / 0 | — | — | 3 fitted (kappa, 5.41, L*) |
| MUT1 member | 11 / 4 / 2 / 0 / 0 | 9 / 3 / 1 / 0 / 0 | — | — | 8 |
| MUT2 action (after its erratum) | 11 / 4 / 2 / 0 / 0 | 9 / 3 / 1 / 0 / 0 | — | — | 4 |
| LCDM (record, LCG1 / LAW2) | 7 / 5 / 1 / 4 / 0 | 7 / 3 / 0 / 3 / 0 | DOES NOT BEAT / DOES NOT BEAT | DOES NOT BEAT / DOES NOT BEAT | 0 / halo relations + 6 cosmological |
| LCDM with LFX1's G13a | 8 / 4 / 1 / 4 / 0 | 8 / 2 / 0 / 3 / 0 | TRADE / TRADE | DOES NOT BEAT / TRADE | same |
| **Superfluid DM** (BK / BFK published law) | 3 / 3 / 0 / 5 / 6 | 3 / 2 / 0 / 4 / 4 | TRADE / TRADE | TRADE / TRADE | 0 / 3 |
| Superfluid DM (record: QX28 / QXA1) | 1 / 6 / 0 / 5 / 5 | 1 / 5 / 0 / 4 / 3 | DOES NOT BEAT / DOES NOT BEAT | DOES NOT BEAT / DOES NOT BEAT | (record) |
| **SIDM** (sigma/m 3 cm^2/g) | 7 / 4 / 1 / 5 / 0 | 7 / 2 / 0 / 4 / 0 | TRADE / TRADE | DOES NOT BEAT / TRADE | 0 / 1 + LCDM's |
| **MOG / STVG** (alpha 8.89, mu 0.042 / kpc) | 6 / 4 / 1 / 5 / 1 | 5 / 3 / 0 / 4 / 1 | TRADE / DOES NOT BEAT | DOES NOT BEAT / DOES NOT BEAT | 0 / 2 |
| **Emergent gravity** (Brouwer's lensing assumption) | 2 / 3 / 0 / 2 / 10 | 1 / 2 / 0 / 2 / 8 | TRADE / TRADE | TRADE / TRADE | 0 / 0 |
| Emergent gravity (lensing strict: no metric) | 1 / 2 / 0 / 2 / 12 | 0 / 1 / 0 / 2 / 10 | TRADE / TRADE | TRADE / TRADE | 0 / 0 |
| **Fuzzy DM** (m 1e-22 eV) | 8 / 4 / 1 / 4 / 0 | 8 / 2 / 0 / 3 / 0 | TRADE / TRADE | DOES NOT BEAT / TRADE | 0 / 1 + LCDM's |

BEATS needs at least as many passes and no more fails, with one strict. TRADE means fewer passes and fewer fails, or
more of both. Certified in `RVL1.lean` (exit 0); `RVL1_MUTATE.lean` (MOG's G10 flipped to PASSES) exits 1.

## 3. Per gate (rivals; I = inherited from LCDM's record word by the rival's construction, NP = not predicted, NG = not graded)

| gate | form B | SFDM (BK law) | SIDM | MOG | EG | FDM |
|---|---|---|---|---|---|---|
| G0 (via G0b) | FAILS | NG | NG | NG | **FAILS** (no action) | NG |
| G1 Cassini quadrupole | PASSES | NP | PASSES (I) | **PASSES** (anomalous tide 4.6e-32 s^-2, line 5.2e-27) | NP | PASSES (I) |
| G2 wide binaries | FAILS | NP | FAILS (Newton) | **FAILS** (gamma_v - 1 = 3.7e-11) | NP (as isolated: gamma_v 1.80, beside) | FAILS |
| G3 PPN / planets | PASSES | NP | PASSES (I) | **FAILS** (light bent 9.89 x GR at the Sun, universal alpha; D4) | NP | PASSES (I) |
| G4 c_T | PASSES | PASSES (I) | PASSES (I) | PASSES (I) | NP | PASSES (I) |
| G5 slip | PASSES | NP | PASSES (I) | PASSES (I; no metric slip) | NP | PASSES (I) |
| G6 Pal 4 | PASSES | NP | PASSES (I) | **PASSES** (anomaly 3.8e-5 of g_N) | NP (as isolated: boost 12.5, beside) | PASSES (I) |
| G7 no particle (letter) | PASSES | FAILS | FAILS | PASSES | PASSES | FAILS |
| G8, G9 | PASSES | NG | NG | NG | NP | NG |
| **G10 (via G10c)** | FAILS | **FAILS** | **FAILS** | **FAILS** | **FAILS** | **FAILS** |
| G10a (beside) | PASSES 0.0560 / 0.0558 | **PASSES 0.0553** | FAILS 0.127 | FAILS 0.133 | FAILS 0.096 | NG (LCDM NFW twin 0.154) |
| **G11 (via G11a)** | FAILS (chi2 199) | FAILS (I) | FAILS (I) | **FAILS** (chi2 744 metric; 715 matter force) | **FAILS** (chi2 131) | FAILS (I) |
| G12 MW curve | PASSES | NG | NG | NG | NG | PASSES (I) |
| **G13 (via G13a)** | FAILS (+4.41 / +4.07) | PASSES (I, FRAGILE) | PASSES (I, FRAGILE) | **PASSES** (Z -1.56 / -1.63) | **PASSES** (Z +0.22 / -0.21; Brouwer's assumption) | PASSES (I, FRAGILE) |
| G14 CMB | PASSES | PASSES (I) | PASSES (I) | NP | NP | PASSES (I) |
| G15 DR4 label | ND | NP | ND | ND | NP | ND |
| G16 | ND | NG | NG | NG | NG | NG |

## 4. The computed rows in numbers

**G10c on LAW2's measured rows** (LCU1's grade; median Delta; word):

| model | raw HUDs (91) | FRIDA (9) | SPARC R5 (control) | AGC 114905 |
|---|---|---|---|---|
| form B canonical / alt | -0.507 / -0.545 FAILS LOW | -0.346 / -0.384 FAILS LOW | -0.003 FITS / -0.040 | -0.996 / -1.033 |
| SFDM (a0 0.866e-10, a_N + sqrt(a0 a_N)) | -0.519 FAILS LOW | -0.367 FAILS LOW | -0.040 NO VERDICT | -1.014 |
| EG (a_M = cH0/6) | -0.570 FAILS LOW | -0.416 FAILS LOW | -0.083 NO VERDICT | -1.064 |
| MOG | +0.126 NO VERDICT | **+0.296 FAILS HIGH** | **+0.331 FAILS HIGH** | -0.407 (2 s = 0.40, just outside) |
| SIDM R1-R4 | -0.52 to -0.55 FAILS LOW | -0.36 to -0.38 FAILS LOW | -0.06 to +0.01 | V_c 2.5 % point 59-65 km/s: 23.7 NOT ALLOWED |
| FDM R1-R4 (= NFW) | -0.52 to -0.55 FAILS LOW | FAILS LOW | | NOT ALLOWED |

- **MOG fails the other way.** Its Yukawa boost is only ~1.3 at 5-10 kpc, so it under-lifts FRIDA and SPARC's dwarfs by
  0.3 dex. That is the known dwarf problem of universal-alpha MOG.
- **SIDM's core does not reach the HUDs.** With sigma/m = 3 cm^2/g (baryons left out, which is generous to SIDM), the
  median r1 is 7.5 kpc and the core r0 1.2 kpc. The HUDs are measured at 8.2 kpc, so the enclosed mass there is almost
  NFW's. SIDM reads like LCDM.
- **FDM's soliton** (r_c 0.43 kpc) sits inside 3 r_c for none of the HUDs.

**G10a** (PD1 / QX8 SPARC grader, Upsilon refit, line 0.0660):
- SFDM 0.0553 PASSES;
- EG 0.0960, SIDM 0.1275, MOG 0.1328, LCDM NFW twin 0.1535: all FAIL.
- Form B: K0 0.05605 / 0.05583 with the exact-field table, 0.0541 / 0.0537 algebraic.

**G11a** (LFX1's chain, ISO1's isolated sample; CENTRAL logA per group 0.1 / 0.2 / 0.3 / 0.5-1.1 / 1.3-2.7 Mpc):
- EG: -0.047 / +0.005 / -0.005 / -0.011 / **-0.179 (-7.2 sigma)**, chi2 131.1 / 48. FAILS, the closest model the
  record has graded on this row.
- MOG (metric): -0.155 / +0.140 / +0.388 / +0.676 / +0.863, chi2 743.5. FAILS: the lensing falls too fast. A Yukawa
  with 1/mu = 24 kpc gives a point mass of 9.89 M_b beyond 0.1 Mpc, not an extended halo.
- Form B 199 / 196. LCDM 8954.

**G13a** (ZN4's G-OUT-M3 via LFX1's injection; |Z| <= 2 in both h cells at a graded f*):
- MOG, metric and matter force alike (identical beyond 1 Mpc): -1.556 / -1.631 at f* 0.034, PASSES (-1.95 / -2.01 at
  f* 0.0615).
- EG: +0.216 / -0.209, PASSES.
- Form B +4.41 / +4.07. LCDM -1.09 / -1.30.

## 5. What this means

The rivals do not escape the walls form B hits. They swap one wall for another:
- **Dark-matter rivals** (SIDM, fuzzy, superfluid): they inherit LCDM's cluster pass and its lensing fail. Their halos put
  the HUDs 0.5 dex too high, as LCDM's do.
- **MOG**: passes clusters with a flat 9.89 x baryons, but loses the dwarfs (G10a, FRIDA), the lensing profile (G11a)
  and, with universal alpha, the solar-system light bending.
- **Emergent gravity**: the best single lensing fit on record and a cluster pass. But it has no action and no metric, so
  its lensing is an assumption, and it predicts nothing for the solar system, wide binaries or Pal 4.

G10c fails for every theory graded. The deficit sits in the data at the measured radius: these discs need less
gravitating mass than their baryons imply in every picture. That is LAW2's finding, now shared by five more theories.
The most useful next step is still the resolved HI rotation curves (HIP1's 16 targets).

## 6. Controls

| control | result |
|---|---|
| K0 LCU1 R1+NFW HUD median | -0.6616 (record -0.661) PASS |
| K0 LAW2 raw HUD form B | -0.5066 / -0.5449 PASS |
| K0 predict_gen = LCU1 predict, same draws | 0 PASS |
| K0 G10a form B exact field vs PD1 L0 | 0.05605 / 0.05583 exact PASS |
| K0 G11a form B vs ISO1 | 199.1118 / 195.8267 exact PASS; LCDM L0 8954.5416 vs LFX1 8954.1425 (rel 4.5e-5) FAIL at 1e-6, words identical: D3 |
| K0 G13a injection off vs ZN4 / LCDM primary vs LFX1 | 0.0 / -1.0923 exact PASS |
| K0 form B 10/5/2, LCDM 7/5/1/4 through the card | PASS (both footings) |
| K1 SFDM a0 = alpha^3 Lambda^2 / M_pl | 8.66e-11 vs 0.87e-10 PASS |
| K1 EG a_M = cH0/6 | 1.133e-10 PASS; general formula = point-mass closed form PASS |
| K1 MOG G_inf / G, range | 9.89, 23.8 kpc PASS; shell sum -> point mass 6e-4 (innermost shell) |
| K1 FDM r_c(1e9) | 1.6 kpc (by construction) |
| K1 SIDM matching | M and rho continuous at r1 to 4e-7 / 7e-16 PASS |
| MUTATE SFDM a0 x 0 / MOG alpha 0 | = Newton on every HUD (+0.2944), moves > 0.3 dex PASS |
| MUTATE SIDM sigma/m -> 0 | = NFW on the same draws to 1.8e-15 PASS |
| MUTATE MOG alpha 0 in G11a / G13a | = baryon point mass exactly; chi2 moves; G13a = LFX1's zero-mass path PASS |
| Lean | RVL1.lean exit 0; RVL1_MUTATE.lean exit 1 |

By-hand guess (criteria section 9) against the outcome:
- right: no rival beats form B; SIDM and FDM TRADE; G10c fails for everyone.
- wrong: G13a, where MOG and EG pass (EG's letter tally goes 1 -> 2).
- MOG's tally landed as guessed (6 / 4) but for different reasons: G3 fails (D4) and G13a passes.

## 7. Files

FROZEN_CRITERIA.md, DEPARTURES.md, `rvl1_g10.py` (G10c, G10a, K0, K1, MUTATE, analytic rows -> `rvl1_g10.json/.out`),
`rvl1_g11a.py` (-> `rvl1_g11a.json/.out`; `--null` -> `rvl1_g11a_null.json/.out`), `rvl1_g13a.py` (-> `rvl1_g13a.json/.out`,
`cache_g13a/`), `rvl1_card.py` (-> `rvl1_card.json/.out`, `RVL1.lean`, `RVL1_MUTATE.lean` and their `_lean.out`). No raw data.
