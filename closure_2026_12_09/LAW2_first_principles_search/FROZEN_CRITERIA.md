# LAW2 — first principles: which healthy action, with the fewest fitted constants, best explains the 17 gates' data?

Frozen criteria, committed ALONE before any LAW2 code or number. Later decisions go in DEPARTURES.md, each saying
whether any LAW2 number had been seen.

**Carl's words (2026-12-09, typed in chat, relayed by the parent session):** "i dont have any core rules.. i just want
to get to the truth on first principals". So nothing about form B is fixed in this lane:
- not the law's form;
- not a0 = cH0/5.79 as a0's origin;
- not the khronon carrier;
- not the 5.41 share.

Form B and its best variants are members to compare, and LCDM's like-for-like readings stand beside them. **Adopts
nothing; changes no gate word; form B stays the record until Carl dates an adoption.** kappa = 1/2 and 5.41 FITTED
where form B is quoted. Footings (canonical a0 9.3603e-11, alt 1.1312e-10) are never pooled. A rival reading needs no
footing and is printed once.

## 0. Read before this file

- LAW1 (criteria 5c72b0afed, result 85631bd1e8): its RESULT, its code and its numbers. LAW1's finding: the record's
  G10c table places the HUDs at R_out = k r_h (y ~ 0.0024). At RAW10's measured radius the 91 raw HUDs sit at
  y ~ 0.029, inside SPARC's range, and no own-field key switches any of them.
- LFX1 RESULT (the like-for-like fail ledger) and the head of LCG1 RESULT (LCDM on the same gates: PASSES G1, G3, G4,
  G5, G6, G12, G14; FAILS G2, G7, G10, G11, G13; NOT DECIDED G15; NOT IN THE RECORD G0, G8, G9).
- LCU1's head and `lcu1.py` machinery: abundance matching R1 Moster / R2 Behroozi / R3 Read / R4 HI-halo, Dutton &
  Maccio c(M) with 0.11 dex scatter, NFW or DC14 cores (8 combinations). On the record's HUD table LCDM reads
  -0.60 to -0.68: a shared fail.
- RAW_CUBE's corrected AGC 114905 point: i = 25 +- 4 deg, V = 23.7 km/s at 9.9 kpc (17.6-32.0 over i 29-21 deg),
  Delta -0.837 / -0.876. The "V ~ 12 km/s" in the relay is the superseded D10 reading; it is reported beside, never
  graded.

No LAW2 number exists.

## 1. Rule 0 — the separation test (frozen; run before any search)

Before anything is fitted, a family must name the physical variable v that would switch its law. That variable must
separate the galaxies that need a lift from SPARC **at the radius where each was measured**.

**Groups:**
- **L (need a lift):** RAW10's 91 raw HUDs at RAW10's R_kpc and M_b (`raw10_table.csv`, kind hud), with M_star, M_HI
  and r_h by name from G10C_KEY's `load_huds`; FRIDA's 9 (HLD1's `frida_rows`, measured HI radius and inclination);
  AGC 114905 at 9.9 kpc (RAW_CUBE C+D; M_star, M_HI and r_h from the Leisman table through the same recipe).
- **S (follow the law):** SPARC, exactly LCU1's R5 selection: Q < 3, inc >= 30 deg, last three rotation-curve points,
  g_bar from the mass models, M_star = 0.5 L_3.6, M_HI = 1.33 M_HI, r_h = R_eff.
- **C (control, need no lift, sit above the law):** HLD1's 11 Coma UDGs.

**Candidate variables.** All are unit-free, built from SI quantities and the forced constants G, c, a0, H0,
Sigma_0 = a0/(2 pi G), and evaluated at the measured radius R:

| tag | v | what it stands for |
|---|---|---|
| V1 | y = g_bar / a0 | field strength = surface-density key (Sigma / Sigma_0 ~ 2y) |
| V2 | (2 g_bar / R) c^2 / a0^2 | tide = mean enclosed density |
| V3 | g_bar R / c^2 | potential depth |
| V4 | G M_b a0 / c^4 | baryonic mass |
| V5 | R a0 / c^2 | size |
| V6 | M_gas / M_b | gas fraction: a state key; an equivalence-principle cost if carded (LAW1 section 3) |
| V7 | (M_star / (2 pi r_h^2)) / Sigma_0 | stellar surface density |
| V8 | R / r_h | extent of the measured radius in stellar half-light radii |
| V9 | H0 R / (g_bar R)^(1/2) | local dynamical time vs the Hubble time |
| M1 | inclination (deg) | **measurement diagnostic, not a key**: if it separates, the deficit tracks how the galaxy was measured |
| — | g_ext / a0; sigma / V | **NOT TESTABLE**: no per-galaxy value on disk; the family is closed for lack of data, said so |

Global constants (a0's value, a0's origin, the share, the carrier) are not variables. They move L and S together, so
they cannot separate the groups by construction, and families that differ only there are closed at rule 0 for G10c.

**Test (per variable, per footing where a0 enters).**
- AUC(L_HUD vs S) and AUC(L_FRIDA vs S), oriented by the HUD AUC.
- **SEPARATES** iff all six hold:
  1. both AUCs >= 0.90;
  2. at the threshold t* that maximises balanced accuracy between the HUDs and S: >= 70 % of the raw HUDs on the lift
     side and <= 10 % of SPARC;
  3. AGC 114905 on the lift side;
  4. the Coma median on the SPARC side;
  5. R2 jitter (0.05 dex Gaussian on M_b, M_star, M_HI, R and r_h, 20 draws, seed 20261209): both AUCs >= 0.85 in >= 19
     of 20;
  6. units: v unchanged to 1e-12 under length / time / mass unit changes.
- Otherwise **FAILS SEPARATION**, and every family switched by v is **closed without a search**.

Two-variable separation: the same test on the best linear discriminant in (log v_i, log v_j), fitted on HUD vs S (each
pair of V1-V9). It counts only if the pair's members are both computable from one action's fields.

## 2. The rival reading for G10c, like for like (frozen)

LCU1's `predict` (8 combinations, its scatter, ND 4000 draws, seeds as LCU1) on the same rows and radii as rule 0. For
each object: Delta_LCDM = log g_obs - median log g_LCDM.
- g_obs for the raw HUDs = RAW10's V^2 / R. RAW10's Delta uses g_N = G M_b / R^2, so g_obs = g_N nu(y) 10^Delta.
- g_obs for AGC 114905 = (23.7 km/s)^2 / 9.9 kpc.

**Words per combination**, using LCU1's `grade`: FITS / FAILS LOW / FAILS HIGH / NO VERDICT, for the raw HUDs, FRIDA and
SPARC. Beside them: form B's (law's) median on the same rows, per footing.

**AGC 114905:**
- the LCDM V_c(9.9 kpc) 16-50-84 % band per combination;
- **ALLOWS** iff 23.7 km/s lies inside the 2.5-97.5 % band;
- the band's 2.5 % point compared with 17.6 (i = 29 deg) and with the superseded 12.4.

## 3. The search (only over families whose variable passes rule 0)

- **Grammar:** LAW1's, opened. The law is nu(y, v) = 1 + S_X(v) (nu_F(y) - 1).
  - nu_F ranges over {simple (form B), standard, exp, deep MOND}.
  - a0 is free (one fitted constant) or forced (cH0/5.79).
  - S_X uses LAW1's shapes over each SEPARATING v and its pairs.
  - The carrier is K, D, Q or A with MUT1's health.
  - The cold sector is MUT1's set (rules / action / none).
- **Stage (b) at the measured radius:**
  - the raw-HUD median Delta' >= -0.10 and the FRIDA median >= -0.10;
  - SPARC (LCU1 R5): median Delta' in (-0.034, +0.031) and injected rms <= 0.0344 dex;
  - Coma passes HLD1's H1.
- **Then:** LAW1's funnel (health, c_T, card through MUT1's wrapped `evaluate`, hold-out, red team R2 / R3 / R4 and
  nulls), unchanged.
- **Fitted constants N:** counted per member (shape constants + a0 if free + MUT1's screen constants + the share if
  fitted).

## 4. The comparison and the words

**Table.** One row per gate G0-G16, with these columns:
- form B (record card);
- MUT1's 11/4/2 seed;
- LAW1's best;
- any LAW2 member that reaches a card;
- LCDM (LCG1's word, updated by LFX1 where LFX1 graded a newer like-for-like number, and by section 2 for G10c).

Where the data favour the rival on a gate, the table says **RIVAL FAVOURED** on that row. Where both fail, it says
**SHARED FAIL**.

**Ranking:** by (PASSES, -FAILS, -NOT GRADED) and then by fewer fitted constants. The constants are counted from each
member's own record: form B (kappa, 5.41, L = 25 pc), MUT1 (its n_fit), LCDM (its published relation constants, not
counted as fitted per object, said so).

**Lane word per footing:**
- **PASSES ALL 17:** a LAW2 member at 17/0/0 with every control, the hold-out, the red team and a fresh-process regrade.
- **BEATS FORM B (tally):** more PASSES and no more FAILS than 10/5/2, with hold-out and red-team status.
- **TIES.**
- **NO MEMBER BEATS FORM B.**
- **NO VERDICT** if a control fails.

Plus one plain sentence naming the best explainer among {form B, MUT1 seed, LAW2 members, LCDM} at its own tally, and
the rows where the rival is favoured.

## 5. Controls

- **K0:**
  - LCU1's machinery reproduces LCU1's R1+NFW HUD median on LCU1's own table (within 0.005 dex);
  - form B and the MUT1 seed reproduce 10/5/2 and 11/4/2 (LAW1's card code);
  - RAW10's raw HUD median Delta reproduces -0.507 / -0.545.
- **K1 (planted separation):** a synthetic variable equal to v + 2 dex on the HUD rows must pass rule 0, and the same
  variable shuffled across L and S must fail it.
- **MUTATE:**
  - LCDM halo mass x 0 must equal baryons-only Newton on every row;
  - a0 x 10 must flip the law's medians (|change| > 0.3 dex).
- **Lean:** the rule-0 bookkeeping (variables x conditions), the comparison tallies (main exits 0), and a twin with one
  planted SEPARATES (exits 1).

## 6. By-hand guess (written before any code)

At the measured radius the HUDs look like SPARC's low-mass gas-rich dwarfs in field, tide, depth, mass and size, so
V1-V5 and V9 FAIL SEPARATION. Gas fraction separates HUDs from most of SPARC but not from SPARC's gas-rich dwarfs, so
V6 fails. Stellar surface density (V7) and extent (V8) are the most likely to separate the HUDs (ultra-diffuse by
selection), but FRIDA or AGC 114905 will break them. Inclination (M1) may separate: the HUDs and FRIDA are low-i
systems. If so, that points to measurement, not physics. Guess: **every family closed at rule 0, no search, NO MEMBER
BEATS FORM B.** LCDM's halos on the measured rows put the HUDs too high by ~0.5 dex: SHARED FAIL on G10c. For AGC
114905, LCDM's 2.5 % V_c point stays above 23.7 km/s (does NOT ALLOW). Best explainer at its own tally: MUT1's seed
11/4/2. LCDM is favoured on G13a (LFX1) and on no row LAW2 can change.

## 7. Operations

No network. No raw data committed. Heavy compute only if a family passes rule 0 (background, preemptible, disk
watchdog at 15 GB). Commits with explicit paths; push by replay onto origin/main. "Carl's", never "owner".
