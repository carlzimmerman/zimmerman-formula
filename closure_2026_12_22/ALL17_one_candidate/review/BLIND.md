# BLIND: reviewer's own numbers and words, written before any lane result was opened

Written 2026-12-22, 10:06 EST. Of the lane's folder only `FROZEN_CRITERIA.md` had been opened (09:52). File NAMES in the folder were seen in listings (DEPARTURES.md, RESULT.md, `all17_*`); no contents.
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. The cold component is a field, never a particle.
Programs: `rv_cand.py` (the candidate, own code), `rv_g11a.py`, `rv_g10a.py`, `rv_g12.py`; outputs `rv_*.out`.

## Stage 1. Numbers

**(a) G11a**, the gate's own harness (ISO1 over KRR1, stored grader unedited, CENTRAL corner; its five known answers pass). PASS: chi2 <= 73.68 on 48 points and all five groups within 2 sigma of 1. Amplitudes at 0.1 / 0.2 / 0.35 / 0.5-1.1 / 1.3-2.7 Mpc.

| curve | chi2 | p | five amplitudes | word |
|---|---|---|---|---|
| law, canonical | 127.03 | 5e-9 | 1.074+-.064, 1.226+-.069, 1.252+-.071, 1.368+-.062, 1.088+-.077 | FAIL (record 127.03) |
| law, alt | 95.08 | 6e-5 | 0.984+-.059, 1.120+-.063, 1.142+-.065, 1.246+-.056, 0.990+-.070 | FAIL (record 95.08) |
| **C1** canonical | **72.33** | 0.0131 | 0.936+-.056, 1.009+-.057, 0.997+-.057, 1.079+-.049, 0.922+-.065 | **PASS**, by 1.35 |
| **C2** canonical | **88.88** | 0.0003 | 0.968+-.058, 1.060+-.059, 1.035+-.059, 1.102+-.050 (+2.04 sigma), 0.923+-.065 | **FAIL**, on both conditions |
| **A1** alt | **74.20** | 0.0090 | 0.912+-.055, 1.004+-.056, 1.004+-.057, 1.082+-.049, 0.904+-.064 | **FAIL**, by 0.52 in chi2 only |

Neighbours and hosts: the harness puts neighbours inside its turnaround radius in as bare baryons (its counted-once fix) and uses the galaxy's own profile for farther neighbours and for hosts; I kept that. Moves in chi2 (C1 / C2 / A1):
neighbours and hosts by the law only 69.85 / 87.63 / 72.10 (**A1 would then pass**); near neighbours with their full own profile 169.81 / 177.45 / 175.53. The other two corners fail for every curve.

**(b) G10a** (175 galaxies, 3391 points, line 0.0660 dex): law 0.05409 canonical / 0.05372 alt (record 0.0541 / 0.0537); C1 0.05491, C2 0.05438, A1 0.05449. All PASS.

**(c) G12** (adopted rule, both scorers unedited; baryons lg 10.814 to 10.889; M200 2.38e12, escape speed 588 km/s). "Round" = form B's sealed curve RM-v plus the cold pull; "disc" = the sealed QUMOND field of the same disc plus the cold pull.

| curve | s, p | cold inside 20 / 50 kpc (1e10) | V20, V50 bands, round | votes against, round | word, round | word, disc |
|---|---|---|---|---|---|---|
| law, canonical | - | 0 / 0 | 193.9-204.8, 176.1-184.5 | Monari twice at 20 kpc | NOT DECIDED (record) | FAILS |
| law, alt | - | 0 / 0 | 200.9-212.0, 183.8-192.4 | Brooks cuts 1, 2, 3 | FAILS (record) | FAILS |
| C1 | 0.823, 3.61 | 0.91 / 4.67 | 199.0-209.5, 187.2-195.0 | Monari one radius; Brooks 1, 2, 3 | **FAILS** | FAILS |
| C2 | 0.821, 8.27 | 0.19 / 1.07 | 194.7-206.1, 178.1-187.6 | Monari one radius; Brooks 2, 3, not 1 | **NOT DECIDED** | FAILS |
| A1 | 0.627, 4.13 | 0.54 / 2.84 | 203.8-214.7, 190.4-198.6 | Brooks 1, 2, 3 | **FAILS** | FAILS |

- **Room on canonical: 1.03e10 Msun inside 50 kpc** (round reading, counted at the lightest baryon variant). 1.00e10 reads NOT DECIDED, 1.05e10 FAILS, for M ~ r and M ~ r^2. The single Brooks cuts turn at 1.03, 0.17 and 0.75e10. On alt there is no room at all (-2.2e10 or less).
- C2 sits on that edge: 1.07e10 at the middle variant, 0.82e10 at the lightest, which is the one that counts.
- **On the disc reading canonical fails with no cold at all**, because the law alone is then too slow at the Sun and at 20 kpc. The record adopted the round curve for form B, whose cold cloud is round. The candidate's law reads baryons, so the disc curve is arguably its own.

## Stage 2. The words

| gate | C1, canonical | A1, alt | reason | rests on |
|---|---|---|---|---|
| G0b | FAILS | FAILS | s, p and 5.41 are set by hand | ARA3:38; brief's rule |
| G1 | PASS | PASS | Q2 1.69e-27 / 1.78e-27 against 5.2e-27 | SHO31 RESULT:9 |
| G2 | PASS, fragile | PASS, fragile | 1.163 / 1.219 in the band at a field of 1.90e-10; fails at 2.32e-10; form B's own table has no PASS cell | ARA3:40; SHO31:11-12, 27-37; PRX1:144-148 |
| G3 | PASS | PASS, thin | Saturn 0.902 / 0.988 of its line at 1.778e-10 | SHO31:15 |
| G4, G5 | PASS | PASS | c_T = c; Psi = Phi | NWT9; SYN11A:37, 39 |
| G6 | PASS | PASS | Pal 4 consistent, p 0.092 / 0.082 | SHO31 |
| G7 | PASS | PASS | a field, no particle species | ARA3:45 |
| G8 | NOT DECIDED | NOT DECIDED | the joined action is healthy, but the screen's key on curved fields was never put into it | SHO30:74; SYN11A:3-6, 40 |
| G9 | PASS, by hand | PASS, by hand | alpha1 -8e-10, alpha2 -1e-10 with the screen carried in by hand | SYN11A:40 |
| G10 | FAILS | FAILS | G10a passes; G10c has no deciding data and then reads FAILS | PRX1:203, 211 |
| G11 | **PASS** (72.33) | **FAILS** (74.20) | stage 1 | KRR1 `grade` |
| G12 | **FAILS** | **FAILS** | stage 1: all three Brooks cuts at 50 kpc go against | G12 decision 12-21b:12, 19 |
| G13 | NOT DECIDED | NOT DECIDED | no survey-team profile; candidate's shear not graded here | PRX1:45-47, 55-56; G13a decision 12-21:3, 18 |
| G14 | NOT DECIDED | NOT DECIDED | CMB era not computed for this action | SHO30:80; SYN11A |
| G15 | NOT DECIDED | NOT DECIDED | waits for a Gaia release after DR4 | PRX1:96-99, 125 |
| G16 | NOT DECIDED | NOT DECIDED | no unused sample, no fixed shape | PRX1:254-257, 273-277 |

**C1 canonical: 9 PASS / 3 FAILS / 5 NOT DECIDED. A1 alt: 8 PASS / 4 FAILS / 5 NOT DECIDED.** If G8 and G14 were carried from the action's record they would read 11 / 3 / 3 and 10 / 4 / 3.

## Stage 2. Could ANY theory read PASS today?

Yes, in principle, for G0b, G1 to G9, G11 and G14: 12 gates. No for five:

| gate | rule | where |
|---|---|---|
| G10 (G10c) | "at least 12 objects, plus AGC 114905's measured inclination and distance from such data"; "G10c PASSES only if both the HUD median and AGC 114905 reach the line"; "no D10c (today)": FAILS. The minimum of 12 was waived (12-09b:16); the distance and inclination were not | PRX1:192-193, 203, 211 |
| G12 | "PASSES if no published vote goes against form B and at least one whole curve votes"; Monari's curve "has no whole-curve vote today" and no other is on record | G12 decision 12-21b:19, 27, 33 |
| G13 (G13a) | the profile must come from "a survey other than KiDS-1000 or a deeper KiDS release", "Produced by those survey teams"; decision: NOT DECIDED on both footings | PRX1:45-47; G13a decision 12-21:3, 9, 18-19 |
| G15 | "Any further sample built from DR4 data in hand is post hoc [...] and reads as information only"; "no D15 (today)": CANNOT BE DECIDED | PRX1:98-99, 125 |
| G16 | "no D16 (today)": NOT DECIDED; "A blind pass may give PASSES only once an equation of the record fixes the round reading's shape" | PRX1:273; 12-09b:13 |

**Highest possible today: 12 of 17, on each footing.** What I tried against it:

1. *A planted theory on G12.* A made-up curve through every published DR4 speed (233.0 at the Sun, 216.4 at 20 kpc, 168.4 km/s at 50 kpc): nobody votes against it and it still reads NOT DECIDED on both footings. Add one made-up published whole curve with independent bins and the same code says PASSES. So the block is missing data, not the code (`rv_g12_planted.out`).
2. *Lower, 11:* G2. PRX1:140 "G2 is read from D15's label" and its table has no PASS cell. The table is headed "G2, form B", and the record has graded other theories by ARA3:40, so I count G2 as open.
3. *Lower, 10:* G11a too. PRX1:240 "no D11a (today)": FAILS, the same form of words that blocks G10c. The difference is only that G11a has data in hand that a theory can fit. **So 12 is a reading, not a theorem; PRX1's "today" rows taken to bind every theory give 10.**
4. *Higher, 13 or 14:* G10c graded on the population data in hand, or G13a read as form B's rule only. Neither is written anywhere as adopted.

12 is a ceiling, not a forecast: it does not say one theory can hold all twelve at once.
