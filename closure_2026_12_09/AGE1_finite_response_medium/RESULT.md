# AGE1 RESULT (2026-12-09): one finite response time of the medium does NOT close G10c

**Word: NO / NO** (canonical / alt). No forced response time, on any assembly map, lifts the HUDs by 0.10 dex while
SPARC keeps its fit and the G10b tilt holds, robustly. One member moved the alt HUD median by +0.150 dex before the
nulls. It held in only 5 of the 20 frozen jitter draws, so the alt word dropped from MOVES to NO. It also needs 16-17
HUDs' baryons to have arrived about 0.13 Gyr ago. That is a seventh of one orbit at the radius where their HI width
is measured, and about eight times younger than their own stellar colours.

This is a TEST lane:
- Criteria `FROZEN_CRITERIA.md` were committed alone and pushed before any code (origin d17aff87fb).
- The code was committed before its first number was read (local 9e0678f79f).
- Two departures, both written after numbers were seen and neither able to raise a word (`DEPARTURES.md`).
- Not blind: the RAW10, LAW2, HISTKEY and KMS1 numbers were known.

Information only; adopts nothing; changes no gate word (that is Carl's decision). kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Cold dark energy is a gravitating field component, never a particle. No network.

## The idea and how it was graded

The medium relaxes toward the law's phantom with one time tau: tau dQ/dt + Q = Q_law (KMS1's equation, in the
galaxy's own clock). Q_law is the phantom of the TOTAL baryon distribution. A galaxy whose baryons arrived a time t_a
ago has built a fraction f of it: f = 1 - e^(-t_a/tau) (step), a ramp variant, or steady growth (bath).

- **Forced tau:** 1/H0, c/a0, a0/(cH0^2) (TA = 3.0 / 2.5 Gyr), 1/sqrt(G rho_crit), the MOND dynamical and orbital
  times TD and TO = 2 pi TD (per galaxy), r_M/c, and KMS1's two clock-sound times.
- **Assembly proxies,** built the same way for every row:
  - the stellar fraction;
  - Sigma_star at fixed M_b (LAW2's separator, read as history);
  - DR10 g-r measured on RAW10's single chain for 91 HUDs, 36 SPARC galaxies and AGC 114905 (a common colour axis
    HISTKEY did not have);
  - the bathtub growth time t_U M_b / M_star (the physically consistent reading: the carrier sees gas and stars).
- **Graders:**
  - G10c on RAW10's 91 raw HUDs, with FRIDA and AGC 114905 frozen as hold-outs;
  - G10a with the faithful PD1 grade (175 SPARC, per-galaxy Upsilon refit, each phantom times its f);
  - G10b with SRF2's tilt proxy.

## 1. Pre-checks: the data do not look like an assembly clock

**P1, within the HUDs** (Delta against each proxy, partial on log M_b; identical on both footings to 0.002):

| proxy | rho | p | partial rho | partial p | reading |
|---|---|---|---|---|---|
| stellar fraction | -0.29 | 0.006 | -0.20 | 0.06 | **wrong sign**: more stars, a deeper deficit |
| Sigma_star / ridge | -0.08 | 0.45 | +0.13 | 0.22 | right sign, not significant |
| DR10 g-r | -0.04 | 0.68 | -0.03 | 0.74 | nothing (Carl's session's +0.11 was the Leisman colour) |

**P4, across the samples,** every proxy separates the HUDs from SPARC:

| proxy | AUC | SPARC median | HUD median |
|---|---|---|---|
| stellar fraction | 0.90 | 0.56 | 0.16 |
| Sigma_star / ridge | 0.95 | 0.86 | 0.17 |
| g-r (36 SPARC / 91 HUDs, one chain) | **0.81** | 0.39 | 0.27 |

The g-r AUC is the first like-for-like colour number on the record, and it falls just short of HISTKEY's ~0.83 bar.
So the proxies separate the classes but do not order the deficit inside the HUD class. A clock has to do both.

**P2, the requirement:**
- The median HUD needs f = 0.19 / 0.17 (only a fifth of its phantom built; three quarters need f < 0.5).
- SPARC needs x = t_a / tau >= 2.8-2.9 to stay within 0.02 dex.
- So the assembly-time contrast between the samples must be >= 1.13 / 1.18 dex.

**P3, cosmic age kills the long global times.** SPARC can be no older than t_U (16.7 / 13.8 Gyr):
- TH: f <= 0.61, SPARC shifts >= +0.15 dex;
- TG: f <= 0.28, shift >= +0.35;
- TC: f <= 0.15, shift >= +0.46.
Only TA (x_max 5.5, f 0.996) leaves SPARC alone.

**P5, colour ages:**
- The HUDs' colour ages (typed log-linear map) have a median of 1.46 Gyr (16-84 %: 0.77-2.47).
- The Sigma_star map at p = 2 needs a median of 0.68 Gyr, and far less for the HUDs it actually lifts (section 3).

**sSFR:** still absent for both samples. The only file-name hit is a quasar H-alpha cube.

## 2. The members (81 per footing + 18 colour members for information)

| member class | best HUD median (canonical / alt) | why it does not count |
|---|---|---|
| TH, TC, TG, TK0, TK9 (any map) | up to +0.29 | G10a FAILS (rms 0.096-0.25; Upsilon pinned at 1.2): SPARC loses its phantom too |
| TA, M2b / step | -0.322 / -0.359 (lift +0.185) | G10a PASSES (rms 0.0598 / 0.0566), but G10b t +0.30 / +0.20, worse than form B's +0.170 / +0.090 |
| TA, M2a / ramp | -0.328 / -0.363 (lift +0.18) | canonical G10a PASSES at rms 0.0656, G10b t +0.50 / +0.41: worse |
| TA, M2c / step | -0.029 / -0.058 | G10a FAILS (0.093 / 0.090) |
| **TO, M2c / ramp** | -0.366 / **-0.395 (lift +0.150)** | alt: G10a PASSES (0.0634, Upsilon 0.54), G10b +0.140 PASSES: **pre-null MOVES**. Canonical: G10a rms 0.0663 against the 0.066 line, so FAILS |
| TD, TL (any map) | lift <= 0.035 | the dynamical time (~20 Myr) is far shorter than any assembly time: f = 1 |
| M4 bath (physical growth) | lift +0.148 / +0.152 at TC, 0.006 at TA | WRONG SIGN: gas-rich HUDs grow slowly relative to their mass, so their phantom is MORE complete; G10a fails where anything moves |
| M3 colour (information) | up to +0.29 | cannot CLOSE: no colour for FRIDA or 139 of 175 SPARC. On the 36 colour SPARC rows the moving members shift SPARC by +0.07 to +0.6 |

**G10c can never CLOSE through phantom suppression.** On LAW2's row (Leisman baryons, RAW_CUBE kinematics) AGC
114905 sits below baryons-only Newton. With f = 0 it reaches only about -0.21, and the best member brought it to -0.208. No
member reaches -0.10 on all three hold-out-inclusive rows on either footing. This is a structural fact, not a tuning
failure.

## 3. Why the one mover is dropped, and what it would need

- **Red team (frozen):** 0.05 dex jitter on M_star, M_gas and r_h. The word held in **5 of 20** draws; the bar is 16. (The jitter moves the proxies only; each row's measured Delta is kept.)
  The member hangs on a few HUDs at the extreme low end of Sigma_star, where t_a ~ t_U (Sigma / median)^2 drops to tens
  of Myr.
- **Physics** (`age1_bounds.out`): its lift comes from 17 (alt) / 16 (canonical) HUDs with f < 0.5. Their required t_a
  has a median of **0.127 / 0.146 Gyr**:
  - their own orbital time at R_out is **0.82 / 0.91 Gyr** (t_a / orbit 0.14-0.15);
  - their colour age is **1.20 Gyr**.
  A disc assembled a seventh of an orbit ago would not show a settled HI width.
- **Permutation null:** 0 of 200 proxy shuffles move. The pre-null mover is not a shuffling artefact; it is a
  low-Sigma_star tail effect that does not survive measurement noise.
- **Look-elsewhere (tau):** even a robust mover would have been look-elsewhere-level. The global-tau windows (D1:
  upper bounds) are 0.24-0.66 dex of the 8-dex grid, so the chance that one of 9 forced ids lands in one is 0.24-0.54
  per map. M4 has no window at all.

## 4. G2 and the rest with the mover's tau (TO), by bound (D2; not KMS1's card)

KMS1's screen with tau = TO (L_v = 167 / 145 pc for 1 Msun at 229.8 km/s):

| test | S max | reading |
|---|---|---|
| DR4 pairs (r <= 1 pc, 0.5-3 Msun, 180-280 km/s) | 8e-5 / 1.1e-4 | G2 (N) PASSES, G2 (B) FAILS (KMS1's tau -> infinity reading) |
| Pal 4 (r <= 25 pc, 50 / 150 km/s) | 2.7e-3 / 3.6e-3 | G6 PASSES |
| the planets | 1e-13 | G1 and G3 safe |

So TO would fit a Newtonian DR4 by motion, but it does not deliver G10c.

## 5. Side effects of the delay (information, no new word; `age1.out` statements)

| tau | KiDS lens f (G11) | cluster shell f, t_a 2 / 5 Gyr (G13) | phantom-growth factor (G14), at most | Sun f (4.57 Gyr) |
|---|---|---|---|---|
| TH | 0.61 | 0.11-0.29 | 0.50 | 0.23 / 0.27 |
| TA | 0.996 | 0.48-0.86 | 0.85 | 0.78 / 0.84 |
| TO | 1.00 | 0.59-0.92 | 0.96 | 1.00 |

- **G11 and G13:** any tau long enough to matter makes G11a and G13a WORSE. Both gates ask for MORE light-bending mass
  in outskirts, and young cluster outskirts lose phantom.
- **G14:** carried by the 5.41 share (CJ1), but the phantom-sourced part of growth falls by up to 15 % (TA) or 50 %
  (TH).
- **The Sun:** under TA the old Sun is only 78-84 % built. That is harmless for G1 and G3, which ask for less.
- **Health:** the term is KMS1's dissipative relaxation. The free mode decays as e^{-t/tau}; G0a is not gradable as
  an action. No new preferred-frame term enters inside a galaxy's own clock.

## 6. What is different from HISTKEY, and what is not

- **Different:**
  - a like-for-like colour axis exists (RAW10's DR10 chain), with AUC 0.81;
  - the key here is a forced dynamical response with no fitted threshold;
  - Sigma_star was tested as an assembly clock.
- **Not different:** HISTKEY's collateral. Whatever slows the HUDs' phantom slows SPARC's low-Sigma_star and gas-rich
  galaxies too, and here G10b's tilt is the first gate to break (TA: t rises to +0.30 / +0.20).
- **New, against the idea itself:** within the HUDs the deficit does not follow any assembly proxy, and the
  stellar-fraction trend has the wrong sign.

## 7. Checks

| check | result |
|---|---|
| K0 | f = 1 reproduces form B: HUD -0.5066 / -0.5449, PD1 rms 0.05627 / 0.05583, G10b t +0.170 / +0.090; tau = 1e-30 s gives f = 1 to 1e-15 |
| R2 units | f unchanged under (kpc, yr, Msun): 3e-14 relative |
| K1 planted mock (TA, M2b, step, 0.05 dex noise) | recovered as the best of 81 members; HUD +0.0008, SPARC +0.0005 |
| M2 | f = 0 at every HUD reaches (+0.294): the grader sees a lift |
| MUTATE m1 (a0 x 10) | 88 of 99 members move the HUD median by >= 0.01 (max 0.87 dex); the run's own controls pass (`age1_MUTATE.out`) |
| Lean | `AGE1.lean`: 162 member rows -> pre-null and final words, exit 0. `AGE1_MUTATE.lean`: the alt mover's red-team count set to 17 makes the certified NO fail, exit 1 |

## 8. Reading (no word change)

A finite response time is a legitimate dynamical idea, and it is healthy in KMS1's form. It is the only way a history
variable can enter a carrier that sees gas and stars alike. But it fails here for three independent reasons:
- **Cosmic age:** the cosmological taus starve SPARC (P3). The one that spares SPARC (TA) breaks the G10b tilt.
- **Wrong direction:** the physical reading of assembly, baryonic growth with the gas included, points the wrong way
  (M4). Only stars-only readings point the right way, and those are LAW2's equivalence-principle problem in time
  clothing.
- **Robustness and physics:** the one mover needs disc ages a fraction of an orbit. It is not robust to 0.05 dex of
  measurement noise.

The motion half of the idea is untouched: KMS1 grades it. G10c's FAILS stands.

**What would change this:** a measured time since the HUDs' gas arrived at R_out, for example from resolved HI
(non-circular motions, warps or lopsidedness as an unsettled-disc clock) for the HI105 sample. If those discs proved
dynamically young (under one orbit), the TO member's physics objection would fall. The jitter fragility would remain.

## Files

| file | content |
|---|---|
| `FROZEN_CRITERIA.md`, `DEPARTURES.md` | criteria (d17aff87fb), D1-D2 |
| `age1.py`, `age1.out`, `age1.json` | the lane run (330 s) |
| `age1_MUTATE.out`, `age1_MUTATE.json` | a0 x 10 |
| `age1_rows.json` | LAW2's measured-radius rows (cache, read-only copy) |
| `age1_bounds.py`, `.out`, `.json` | D2 bounds and the mover's physics |
| `age1_lean.py`, `AGE1.lean`, `AGE1_MUTATE.lean`, `*_lean.out` | the certificate |
| `watch_disk.sh` | disk watchdog (pause below 5 GB free, resume above 8 GB; never fired) |
