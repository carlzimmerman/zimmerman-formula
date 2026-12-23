# FTC1B: the blind second reading of the card. Five fragile passes come back by the frozen table, but only G15 is safe against a less favourable reading of the numbers, and G10c fails

2026-12-23. Rules: `../FTC1_final_theory_card/FROZEN_CRITERIA.md` (333c563302). **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled.
Everything down to "Compared afterwards" was written before any file of the first program with a number was opened (only its criteria, `evidence.json` and `ftc1_lens_models.py` were read).

## My numbers and words (canonical / alt)

| gate | mean +- error, distance in errors | word by the frozen table | smallest f | a less favourable reading of the same rules |
|---|---|---|---|---|
| G10c half 1, the class | -0.379 +- 0.133, 2.10 / -0.418 +- 0.133, 2.39 below the line of -0.10 | STRAINED / STRAINED | needs 1.05 / 1.22 | two of the three readings are the same 112 galaxies: counted as two samples, 4.6 / 5.3 errors, FAILS |
| G10c half 2, AGC 114905 | -0.737 +- 0.131, 4.9 / -0.776 +- 0.131, 5.2 (tilt 31.7 +- 1.9) | **FAILS EVEN SO / FAILS EVEN SO** | none | the full spread of the tilts as error: 3.6 / 3.8, still FAILS |
| G11a, 16 points | chi-square with cost 20.5, p 0.20 / 21.6, p 0.16; groups 1.02 +- 0.06, 0.99 +- 0.06 / 0.98 +- 0.06, 1.01 +- 0.06; all masses +0.24 / +0.20, red minus blue +0.02 / -0.01 | PASSES [FRAGILE] [WEAK] [ONLY WHERE THE TEAM TRUSTS IT], both | 0.30 / 0.25 | "the gate's own line" names every radius group: FAILS |
| G12 Sun | 234.6 +- 1.7, inside / inside | | 0 / 0 | |
| G12 20 kpc | 211.3 +- 3.9 (s 5.8): 1.66 / inside | PASSES [FRAGILE] / PASSES [FRAGILE] | **0.75 thin** / 0 | Eilers and Ou use the same giants; as one vote 2.03, STRAINED / 0.3 |
| G12 50 kpc | 182.8 +- 13.7 (s 18.9): inside / 0.08 | | 0 / 0.14 | only Gaia DR4 votes (the gate's rule): 20 kpc 4.3, FAILS / 50 kpc 4.8, FAILS |
| G13a heavy third (footings alike) | h 0.672: +0.121 +- 0.081, 1.49; h 0.686: +0.147 +- 0.084, 1.74 | PASSES [FRAGILE] [WEAK], both | **0.62 and 0.79 thin** | sizes measured by our later lanes: 2.2 and 2.4, **STRAINED** |
| G13a 17 rows | 22.69 / 20.17 for 17 (h 0.672 / 0.686), p 0.16 / 0.27 | meets 0.05 | 0.77 / 0.68 thin | with the galaxy-motion row p 0.10 / 0.17 |
| G15 as independent | 1.024 +- 0.019, 1.30 / 1.037 +- 0.026, 1.43 | PASSES [FRAGILE], both | 0 / 0 | |
| G15 as one set of stars | 1.050 +- 0.075, 0.67 / 1.054 +- 0.080, 0.67 | PASSES [WEAK]: the unscreened law is only 1.5 / 1.7 away | 0 / 0 | the gate's own line (unscreened law 3 errors off): not met |
| G16, line to the exact field | Moran 1.48, Donlon 1.71 / 1.57, 1.83 | PASSES [FRAGILE] [WEAK], both | **0.59, 0.73 / 0.67, 0.85 thin** | |
| G16, line to the halo | Moran 2.24, Donlon 2.02 / 2.25, 2.21 | | needs 1.18, 1.01 / 1.18, 1.19 | **STRAINED, both** |

**Count by the frozen table: 9 as written + 5 with errors counted (4 of them weak: G11a, G13a, G15, G16), on each footing. Left: G0b, G2, G10c.**
**Count if the less favourable reading stands everywhere: 9 + 0 on both footings** (G15 falls only through the gate's own line). G12 is not weak against Newton (over 7 errors at every radius, rough point-mass value).

## Known answers

- Back: G11a 199.11 / 195.83 (48, stored) and 64.4 / 52.5 (16, published); G12 4.7, 2.9, 4.8 (page: 4.7); G15 2.19 / 2.75; G10c -0.481 / -0.520 (class ends are read, not recomputed); 17 rows 22.69 / 20.17; tilt formula returns the record's -0.309 at 25 degrees.
- Mixed shift = the two single shifts: exact (below 0.05 per cent) on the 16 points. **Not on all 48:** in mass bin 2 it is off by 3 per cent from 1.5 Mpc and by 40 per cent at 2.6 Mpc, where the model crosses zero.
- Planted: form B's own light passes 98 / 99 per cent (needed 90). **Twice its light fails in only 57 / 44 per cent (needed 90), so G11a is [WEAK].** The mass errors swallow a factor of two.
- Sabotage: a third of the bending does not pass (79.6 / 64.6 for 16). Exit 0.
- 48 points, 30 per cent beyond 0.3 Mpc: each far point apart 74.3, p 0.009 / 88.2, p 0.0004; one common error 110 / 118. Groups beyond 0.5 Mpc still 3.0 to 3.9 errors high with separate errors. FAILS EVEN SO in both ways.
- **The law with no cold part passes too,** inside 0.3 Mpc (p 0.045 / 0.060) and with all 48 points and the 30 per cent (p 0.71 / 0.77). Out there it does what form B does not.
- Red masses as ETM1 weighed them (+0.39 / +0.38): 25.3 / 27.8 for 16, p 0.065 / 0.034.

## 5a. Errors that should count against form B and were not

1. **G13a, the one that moves a word.** The page takes sizes from JCF1's criteria. Two later lanes measured them for this very row: shear scale 0.034, not 0.059 (`CLD06_which_shear_scale/RESULT.md:31`), and the heavy third's gas -0.011 +- 0.021 (`CLD07_gas_in_light_clusters/RESULT.md:27`); KiDS also hides sources (+0.007). With these: 2.20 and 2.44 errors, and 2.43 and 2.64 with KiDS's own centre. STRAINED. (The 17 rows together get better, not worse.)
2. **G12, and G16's subject.** Khoperskov's local dark density from Gaia DR4 lies 3.6 errors above form B's nearest reading on canonical, 2.3 on alt (`DR4LIT7.../RESULT.md`, section 4). It is not on the page. Caveat in the source: it assumes a round halo. The same paper's curve gives 224 to 226 km/s at 20 kpc (stars end at 9.2 kpc); added as a vote, canonical goes to 2.18, STRAINED.
3. **G8** passes by a rule Carl chose after the grade; by the light-cone rule it FAILS (`RHOC2.../RESULT.md`, G8 row). **G6 and G14** pass by construction (L* and 5.41 are fitted to them; same table). The sheet should print this beside the nine.
4. **G1, G3, G6** are graded for a body at rest in the clock; for a moving one `MBF3.../RESULT.md:108` says the static solution need not hold. The record argues that G1, G3 and G6 pass at either end (`MBF1.../RESULT.md:272-275`), but nothing there is recomputed, and it calls G6 NOT EVALUABLE in motion.
5. I found no measured bias that turns G1, G3, G4, G5, G7 or G9.

## 5b. Where the rules are ambiguous

1. **"The gate's own line is met" (section 3) against the lines of section 4.** They differ for G12 (only Gaia DR4 votes, and a whole curve must vote), G13a (Carl's decision: no pass from data in hand), G15 (the unscreened law must be 3 errors away) and G16 (no pass without one fixed shape). By their own lines none of the four passes. For G11a the gate asks for every radius group.
2. **G11a's vote leaves out the range the gate is about,** 0.5 to 1.1 Mpc. The team's 30 per cent is for satellites its isolation misses; the gate's model already adds neighbours (ISO1), so part of that error may be counted twice.
3. **G16, "nearest reading".** The record holds two fits. Along one, form B's round reading is 1.5 to 1.8 errors off, along the other 2.0 to 2.3. The evidence quotes only the first.
4. Red-blue shift: put on red only or split evenly makes no difference (p 0.198 / 0.197). f: whether a bias is scaled too moves G13a by 0.03 to 0.06.
5. G10c's three readings share galaxies (above). [WEAK] for G13a: the heavy third alone could not see 25 per cent (1.0 to 1.3 errors), the 17 rows could (2.7 and 3.4).

## 5c. Values in this repository that were left out

- **Wide pairs:** our own corrected values 1.110 / 1.145 (`DR4RES1_v2_1_parallax/CARLS_DECISION...:8`): nothing changes. Bayraktar's first estimator, 1.133 +- 0.068, left out where the second, 1.054, was taken (`S4_DR4_WB_ARITHMETIC.json`): 1.57 / 1.67, passes. **Devine's pairs read by our own estimator, 1.170 +- 0.050 / 1.163 +- 0.053 (`PREREG_OPEN_ROWS.md:87`): in place of Devine's value 2.16 / 2.20, STRAINED** as independent; 0.9 as one set. So who counts, not the stars, decides.
- **Milky Way:** Brooks's two other cuts (167.7, 168.0) and Monari's second fit are left out; neither changes a word. Dillamore's speed at the Sun is rightly out (it returns its prior). Without DESI, 50 kpc reads 2.2 / 4.8.
- **Tilts:** the five are the measured ones; 11 to 15 degrees in the record are fits to a law. **Distance:** 68 +- 13 Mpc is a fit too. TLT1 finds that fits at this resolution read low tilts too high, which would help form B; it is NOT EVALUABLE.
- **Shear scale:** HSC over KiDS +0.029 +- 0.017 (CLD06), +0.073 +- 0.037 (LSC1), +0.0835 +- 0.029 (used). The largest was used.

## 5d. Brouwer et al. 2021, checked on the web copy (through a page reader, not word by word)

| statement | found |
|---|---|
| isolated only inside 0.3 Mpc (h 0.7) | yes, section 5.2 and figure 3, for the photometric KiDS sample; GAMA's lenses are trusted further out |
| 0.2 dex systematic on star masses | yes, section 3.3; shown as a range beside the error bars |
| 0.14 dex between red and blue | yes, section 5.4: a factor 1.4 between two mass methods. All biases together at most 0.17 dex |
| 30 per cent beyond 0.3 Mpc from satellites | yes, section 5.2 |
| what red against blue needs | at least 0.4 dex, which the team calls unlikely; or gas haloes round the red ones only |

The page is right on all five. My fit needs almost no red-blue shift inside 0.3 Mpc, but a shift of all masses by 1.2 / 1.0 of its error.

## Compared afterwards (the first program's files opened now)

One sentence above was put right after opening, from its source and not from the first program: 5a item 4 on G6. All numbers and words of the tables are as written before.

**The word of every gate is the same on both footings: 9 + 5, with G0b, G2 and G10c left.** Differences:

| where | first program | here | why, and what stands |
|---|---|---|---|
| [WEAK] on G15 | not weak | **weak** | read as one set of stars the unscreened law is 1.6 / 1.8 errors away (here 1.5 / 1.7). The rule says 2, and form B must pass in both ways. [WEAK] should stand |
| [WEAK] on G13a | not weak | **weak** | the heavy third tells 1.0 to 1.3 errors, the 17 rows 2.7 or more. The page does not say which part decides; the less favourable is weak |
| count of weak passes | 2 of 5 | 4 of 5 | follows from the two rows above |
| G11a, planted twice the light | fails 72 / 50 per cent | 57 / 44 | its mass shifts stop at +0.6 dex, mine at +1.0, and a fit to twice the light wants +0.6. Weak in both |
| G11a, 48 points | 109.3 / 117.4 | 110.3 / 118.1 (common error); 74.3 / 88.2 (separate) | sum of single shifts against its full grid. FAILS EVEN SO in all |
| G15, one-set error | 0.071 / 0.075 | 0.075 / 0.080 | spread over n or n - 1. No word moves |
| G12, Eilers at the Sun | 229.1 | 228.8 | 8.18 or 8.2 kpc. No word moves |

Both programs found the failure of the mixed-shift check beyond 1 Mpc and the second line of G16. **Not in the first program's result:** the sizes measured by CLD06 and CLD07, which take G13a to STRAINED; Eilers and Ou as one vote, which takes G12 canonical to 2.03; our own estimator on Devine's pairs; Khoperskov's local density; and that G12, G13a, G15 and G16 have lines of their own that these passes do not meet.
It says plainly that G12 fails with Gaia DR4 alone.

Files: `ftcb_gates.py` / `.out`, `ftcb_lens.py`, `ftcb_lens_*.json`, `ftcb_g11a.py` / `.out`.
Termination line: FTC1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
