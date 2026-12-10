**GPB1 verdict: G10c-DATA PARTIAL / PARTIAL (canonical / alt). Selection and axis-ratio effects move the HUDs, but no allowed corner brings them to the line. LCDM moves the same way and still FAILS LOW.**

# GPB1 RESULT (2026-12-10): gap pair B, G10c. Do the untested selection and measurement assumptions make the HUDs look slow?

Lane GPB1, gap pair B of OCS1 (`closure_2026_12_10/OCS1_outside_charge_class/`). G10c is one of the honest open gaps
after Carl's decision (2026-12-10) that made G0b a no-go. TEST lane:
- Criteria `FROZEN_CRITERIA.md` and `STEP0_LEDGER.md` were committed alone before any code (origin 91e87ef4d6).
- The code was committed before its first run (local bb633bfc2f).
- Departures D1 and D2 (`DEPARTURES.md`) are implementation only: D1 is a K0 per-row check that was not in the
  frozen text; D2 makes the MUTATE path match the frozen text. Neither changes a word.

Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. No network.

## 1. Step 0: which data assumptions were untested

`STEP0_LEDGER.md` lists every G10c lane (about 30) and grades each data assumption. Most are already tested on
record, each worth at most a few hundredths of a dex:
- distance: +0.03;
- asymmetric drift and turbulence: +0.02 beyond the central chain;
- beam smearing;
- stellar M/L: +0.03;
- HI flux: +0.03;
- the width conversion K: +0.09;
- R_out: a convention (SMR1).

Gas mass can only deepen the deficit: 1.33 is the primordial helium minimum, and molecular or ionised gas adds mass.
Inclination is tested but unsettled (ORI1 PARTIAL at -0.20 at best; TLT1 NOT EVALUABLE).

Untested and evaluable on disk:
- **1b**: the per-galaxy axis-ratio estimator on a sample that selection makes richer in face-on discs. Ellipticity
  noise and disc ovalness make round discs look flatter.
- **10b**: width-dependent detection acting on the intrinsic speed residual. The sample sits at the limit: peak S/N
  median 5.5.
- **7c**: flux Eddington bias.

Untested and not on disk: non-circular motions, warps, and HI thickness in ring fits (section 6).

## 2. What was tested

One forward model, SEL, built on RAW10's 91 rows with RAW10's own estimator:
- law-obeying discs, with a planted offset delta;
- intrinsic scatter s;
- random tilts;
- observed q with ellipticity noise sigma_m and face-on ovalness eps_d;
- width noise sigma_W;
- detection by RAW10's peak rule or ALFALFA's integrated S/N;
- surface-brightness face-on weight q^beta;
- flux Eddington bias.

delta* is the planted offset whose selected, measured sample reproduces the observed median. The model was run on
648 allowed corners per footing.

## 3. Verdict per footing (frozen rule: CLOSES if best >= -0.10; PARTIAL if lift >= +0.05)

| footing | observed (RAW10) | central corner | best allowed corner [mapped 95 %] | lift | least favourable | word |
|---|---|---|---|---|---|---|
| canonical | -0.507 [-0.569, -0.379] | **-0.419** [-0.491, -0.267] | **-0.207** [-0.304, +0.030] | +0.300 | -0.505 | **PARTIAL** |
| alt | -0.545 [-0.606, -0.416] | **-0.457** [-0.528, -0.304] | **-0.243** [-0.340, -0.011] | +0.302 | -0.543 | **PARTIAL** |

The best corner stacks three generous brackets at once:
- s 0.10 (4x the BTFR scatter);
- sigma_m = RAW10's isophote half-range sq_j (a radial-variation bracket, not a measured noise);
- sigma_W = 1/snr, with eps_d 0.10, peak detection, beta 1.12 and Eddington on.

One factor at a time from the central corner (canonical):
- detection: +0.064;
- sigma_m = sq_j: +0.060;
- s 0.10: +0.056;
- width noise: +0.047;
- eps_d 0.10: +0.033;
- Eddington: +0.008;
- beta: about 0.

The joint best is super-additive: noise and selection compound.

**Post hoc (information; `gpb1_posthoc.py`):** the frozen step 5 applies detection to the noisy width. Physically,
detection acts on the true line. With detection on the noise-free width:
- central corner: -0.458 / -0.497;
- best corner: -0.250 / -0.289 (lift +0.26).

The word is the same.

**Information only:** adding the best lift to RAW10's post hoc all-favourable sweep (-0.358 / -0.396) gives
-0.058 / -0.094. That is one bracket end on top of another, and the two are not independent, since both move the
width conversion. It is not a corrected value.

## 4. LCDM like for like (same forward model, LCDM reference, same corners)

| corner | R1+NFW | range over 8 combinations | word |
|---|---|---|---|
| observed | -0.552 | -0.460 to -0.555 | FAILS LOW |
| central | -0.476 | -0.382 to -0.476 | FAILS LOW (8/8) |
| law's best | -0.276 | -0.178 to -0.276 | FAILS LOW (8/8) |

The correction moves both pictures by the same amount. G10c stays a SHARED FAIL on corrected data.

## 5. Controls (all pass)

| check | result |
|---|---|
| K0 | RAW10 estimator on RAW10's table: -0.5063 / -0.5446 vs stored -0.5066 / -0.5449. LCU1 table R1+NFW -0.6616; raw HUD R1+NFW -0.5542 (LAW2) |
| K-ident | no noise and no selection: delta* -0.5069 / -0.5448 = observed |
| K-plant | 20 pseudo-samples at the most selective corner. Mean bias +0.014 at a truth of 0 and +0.005 at -0.50 (tolerance 0.03) |
| MUTATE | generator plants Newton, recovery keeps the law: K-plant bias -0.80, FAIL, exit 1 (`gpb1_MUTATE.out`). The first, self-consistent mutant (D2) is kept as `gpb1_MUTATE_v1.out` |
| Lean | `GPB1.lean` exit 0 (both words, and central not CLOSES). `GPB1_MUTATE.lean` (canonical flipped to CLOSES) exit 1 |
| by-hand guess | DOES NOT MOVE. Wrong: the noise and selection terms compound to about 3x the guess at the generous corner |

## 6. Reading

- The HUDs are a near-limit sample measured on near-round images. Selection and axis-ratio noise make them read slow
  by about 0.09 dex at central allowed values, and by up to 0.30 dex when every bracket is stacked. That is the
  largest single data lever found since RAW10's per-galaxy tilts.
- It does not close G10c. The best stacked corner still sits 0.11 / 0.14 dex below the line. The central corner sits
  0.32 / 0.36 below.
- It does not separate the law from LCDM. The same correction lifts LCDM to -0.18 to -0.28, still low. The rows stay
  a shared fail, so the equivalence-principle pair (OCS1 pair B) is not dissolved by data here.
- The open data lever that remains is resolved kinematics: non-circular motions, warps, and HI thickness in ring fits.
  Deciding it needs data that are not on disk:
  - the VLA 20A-095 B-configuration visibilities of AGC 114905 (about 1.04 TB raw), or
  - MeerKAT / VLA HI cubes of the Gault+2021 HUDs at well over 3 beams per disc radius.

  This lane did not fetch them.

## Files

| file | content |
|---|---|
| `STEP0_LEDGER.md` | the lane list and the assumption ledger |
| `FROZEN_CRITERIA.md` | the frozen criteria |
| `DEPARTURES.md` | D1 and D2 |
| `gpb1.py` | main run: `gpb1.out`, `gpb1.json` |
| `MUTATE=1 gpb1.py` | `gpb1_MUTATE.out`, `gpb1_MUTATE.json` (plus the v1 self-consistent mutant files) |
| `gpb1_posthoc.py` | `gpb1_posthoc.out`, `gpb1_posthoc.json` |
| `gpb1_lean.py` | `GPB1.lean`, `GPB1_MUTATE.lean` and their `.out` files |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
