# BRC5 RESULT: does structure still grow at the standard rate under balls round the centre?

**Canonical: GROWTH FAILS (matter growth, gas). Alt: GROWTH FAILS (matter growth, gas).**

The far law T2 does it. The galaxy law T1 alone stays inside every line. The third row, the halo count, is FRAGILE by the frozen rule, because the two planned ways of counting disagree. Measured on the mesh, a way I added later, it holds: a halo of a given rank is 0.1 dex heavier, and 0.2 is allowed.

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Five more numbers are set by hand: the power 1/2, the blur r^2/3, X = 100 (1 in T2), sigma = 0.05, the cut L. **Not blind** (quick look, PKW2, BLW2, NWT28 read first). One author, unreviewed.

Known beforehand: (1) with counted halos and no law at all SPARC already passes (0.0589), so a pass there is no evidence for T1. (2) T1 letting go at X = 1 gives good lenses and is ruled out by the straight discs; at X = 100 the discs have no power and the lenses are those of halos alone; T2 is there because of this. (3) sigma = 0.05 was picked on Li et al. and KRR, so a pass there is a fit, not a forecast.

## In plain words

- **Small ripples feel nothing at first order.** The young universe grows as usual. The bounds are proved in Lean; the step from there to a real field is argued and checked by numbers.
- **Lumps that have formed pull too hard on what is still falling in.** T2 acts where the pull is weak, which is the outskirts of every halo. Most of it happens after redshift 1.
- **So matter clumps too much today:** 2.7 / 3.6 per cent on the scale of the line (30 Mpc waves), where 2 is allowed, and 9 to 10 per cent on 6 Mpc waves.
- **Gas clumps too much at redshift 2:** 7.5 / 9.6 per cent, where 5 is allowed. That excess sits in dense gas inside halos. With dense cells clipped it is under 1 per cent there (up to 3.4 in other seeds on the coarser mesh), and the forest stand-in moves by 3 to 4 per cent the other way.
- **A lone halo would grow 2 to 3 times heavier; a halo among neighbours does not,** because they compete for the same matter. BRC4's counted halos stand.
- **Smaller sigma would help.** At 0.02 both rows hold; at 0.03 it depends on the patch of sky.

## 1. The rows (T1 + T2, sigma 0.05)

Per cent of amplitude over the standard run with the same seed and mesh. Worst of the redshifts and scales in the line.

| row | line | canonical | alt | word |
|---|---|---|---|---|
| matter growth, k 0.05 and 0.2, z 2 and 0, 100 Mpc, 256^3 | 2 | **+2.7** | **+3.6** | **FAILS** |
| same, 128^3, seeds 1, 2, 3 | 2 | +2.6, +4.6, +3.1 | +3.6, +6.1, +4.3 | every seed over |
| gas, k 3, z 4.2, 3, 2.2, 20 Mpc, 256^3 | 5 | **+7.5** | **+9.6** | **FAILS** |
| same, 128^3, seeds 1, 2, 3 | 5 | +6.9, +7.0, +5.2 | +8.7, +9.1, +6.9 | every seed over |
| halo at fixed ordinary mass, measured on the mesh | 0.2 dex | +0.03 to +0.14 | -0.08 to +0.19 | holds; FRAGILE by the frozen rule (section 4) |

| term alone (128^3, seed 1) | growth | gas |
|---|---|---|
| T2 | +2.6 / +3.6 FAILS | +6.5 / +8.3 FAILS |
| T1 | +0.02 / +0.03 holds | +0.5 / +0.8 holds |

- **All of the growth miss is at k 0.2 today.** At k 0.05 and at z 2 the change is under 0.8 per cent.
- **How sure:** the mesh's extra pull is 3 to 9 per cent off the exact one, averaged over a lump, so the misses are 0.3 and 0.7 uncertain from that. Twice the time steps changes the misses by 0.3 at most, half the step in ball size by 0.3. In one of three seeds canonical's gas is over the line by less than that (5.2 against 5).
- **Doubt about the growth row:** the miss at k 0.2 depends on the patch of sky (2.6 to 4.6 between seeds; a 50 Mpc box, which holds few such waves, gives +0.5 and +2.0 / +0.7 and +2.5 in two seeds).

## 2. Ripples (question 1): no first-order pull

For a ripple of size eps the energy of T1 and T2 is of order eps^(3q + 3/2), with q the power on the determinant in D. At q = 1/2 that is eps^3, so the pull starts at eps^2. Nothing happens at first order. It would fail for q of 1/6 or less, and without the factor D.
- Lean: `BRC5.lean`, 7 theorems, standard axioms. The twin with six altered statements fails, as it must. Lean covers the bounds; that a real field obeys them is argued in CANDIDATES.md and checked by numbers.
- Numbers (`ripples.out`): energy's power 3.00, pull over ordinary pull falls as eps^1.00, both terms and footings. On the mesh, waves at 1e-4 of their real size change by 0.
- A peak that dies as the ball widens makes the slope of D blow up as (distance)^(-3/4). That can be integrated, so there is no kick.

**How D is formed early, and how much hangs on it.** The blurred density in D is the real one, spread out, with its mean in it, over (1 + X) times the mean. For T2 that makes D = 0.35 times (ripple)^(3/2) early on. It fades with the ripple. A lump with all its mass at a point would give D near 1 at all times, which real early matter never has.

Taking the mean out of rho_s (the excess only, as BRC4 and the edge program do) is the same as lowering X by one. D is then 2.8 times larger early on, and ripples still feel nothing at first order. But **the misses grow by 1.6 to 1.8 times** (64^3, against the same mesh):

| | growth, line 2 | gas, line 5 | lone 1e12 halo, dex | edge for 2e12 Msun |
|---|---|---|---|---|
| mean in rho_s (decides here) | +2.7 / +3.4 | +8.6 / +11.1 | +0.51 / +0.56 | 1.26 / 1.27 Mpc |
| excess only | +4.8 / +6.0 | +13.8 / +17.8 | +0.70 / +0.73 | 1.32 / 1.33 Mpc |

The word is the same both ways. The edge is the Local Group's (measured 0.93 +- 0.12 Mpc; Newton gives 0.99). Here real shells fall in with their true blurred density. The excess-only row agrees with the edge program (1.30 / 1.32), which is an independent check of both. The Local Group's strain does not go away: 2.8 errors.

## 3. One halo (question 2)

Shells of cold and ordinary matter, z 50 to today, T1 + T2, against the same start under Newton. First number: start with the usual growth history. Second: start with the mean profile round a peak.

| standard mass that falls in by today | M200c today, times | mass fallen in, times | held Newton's M200 of today already at z |
|---|---|---|---|
| 1e11 canonical | 5.8, 3.8 | 9.5, 8.6 | 0.93, 0.61 |
| 1e12 | 3.3, 2.3 | 4.7, 4.6 | 0.63, 0.38 |
| 1e13 | 2.1, 1.4 | 2.5, 2.4 | 0.55, 0.18 |
| 1e14 | 1.6, 1.2 | 1.5, 1.5 | 0.44, 0.29 |
| 1e11 alt | 6.7, 4.3 | 10.8, 9.8 | 0.96, 0.67 |
| 1e12 | 3.7, 2.4 | 5.0, 5.1 | 0.65, 0.42 |
| 1e13 | 2.1, 1.4 | 2.8, 2.6 | 0.56, 0.21 |
| 1e14 | 1.8, 1.3 | 1.7, 1.7 | 0.50, 0.24 |

- **This is a halo with no neighbours.** It takes in everything out to its edge, which moves out by 1.2 to 2.2 times. Real halos share that matter.
- T1 changes the mass by 0.06 dex at most. It draws 10 to 50 per cent more ordinary matter into a halo with the usual growth history, and none with the other start. "Larger of the two" gives the same as both added, within 0.06 dex.
- The added mass lies outside 0.1 to 0.3 Mpc. Inside 0.1 Mpc a halo of 1e13 or more loses up to half.
- Step checks move the 1e12 result (0.34 dex) by 0.02 at most. A lot more sideways motion (0.3 instead of 0.1) puffs the halo up so far that M200c no longer sees the gain. The mass fallen in still does.

## 4. How many halos (question 4)

| way of counting | halo at fixed ordinary mass, lg M_b 10 to 11.3, dex, canonical / alt | says |
|---|---|---|
| (a) every halo grows like a lone one | +0.23 to +0.61 / +0.25 to +0.66 | moved, **but impossible**: halos would hold 1.7 to 3 times all the matter there is |
| (b) the lone halo's lower barrier put into the count | -0.24 to +0.01 / -0.26 to +0.01 | holds with one start, just over with the other |
| **(c) measured on the mesh**, same rank, 25, 50 and 100 Mpc boxes | **+0.10 to +0.13 / +0.10 to +0.12** by linked groups; +0.03 to +0.14 / -0.08 to +0.19 by M200c | holds |

- **BRC4's counted halo stands within its 0.2 dex scatter.** The best correction is +0.1 dex, about 25 per cent, much the same at every mass.
- (c) was added after (a) had failed on its own terms (DEPARTURES 11). By the frozen rule the row on its own is FRAGILE, because the ways disagree. It does not carry the word.
- One and the same halo, followed, gains more (0.2 to 0.3 dex near 1e12), and 14 to 39 per cent of the groups join another one. In rank order the two nearly cancel.
- **Table for BRC4:** `halo_table.json`, keys `lgMb` and `canonical|FoF|lgM200c_at_lgMb` (also `|M200c|`, and alt). Outside 11.4 to 14.8 in lg M200c the end value is carried on.

## 5. sigma (question 5, information; 0.05 decides and is not re-tuned)

Least and most over 64^3 and 128^3, one to three seeds (only 64^3, one seed, at 0.08). Canonical / alt.

| sigma | growth, line 2 | gas, line 5 | lone 1e12 halo, dex | edge for 2e12 Msun, Mpc |
|---|---|---|---|---|
| 0.02 | 0.6 to 1.0 / 0.8 to 1.4, holds | 1.8 to 2.1 / 2.5 to 2.8, holds | +0.34 / +0.37 | 1.18 / 1.19 |
| 0.03 | 1.2 to 2.04 / 1.5 to 2.8, on the line | 3.4 to 3.9 / 4.5 to 5.4, on the line for alt | +0.41 / +0.44 | 1.20 / 1.22 |
| **0.05** | 2.4 to 4.6 / 3.4 to 6.1, fails | 5.2 to 8.6 / 6.9 to 11.1, fails | +0.51 / +0.56 | 1.26 / 1.27 |
| 0.08 | 4.6 / 5.4, fails | 15.8 / 19.4, fails | +0.61 / +0.62 | 1.30 / 1.32 |

BRC4's lenses of Li et al. want 0.028 to 0.059 / 0.023 to 0.049 with halos cut at R200, and 0.02 to 0.03 with longer halos. The overlap with growth is thin. Moving sigma there now would be one more fit.

## 6. Controls and limits

- Law off returns the standard run bit for bit. A lone point gives the law to 10 per cent from 4 cells out. The pull is the slope of the energy (median miss 1 per cent in seven random fields; two of the seven miss by 16 and 78 per cent for T2, each with a peak about to die). Net momentum stays within 0.5 per cent of the pull. MUTATE (H and H2 times 2/3) fails, exit 1. Newton's barrier for a lone halo is 1.68 to 1.69.
- **Mesh against exact balls** (`exact.out`): T2 is off by 2 to 3 per cent (median) for one lump, 8 for two, 15 for three close ones; T1 by 3 to 13. Averaged over a lump the ratio is 0.95 to 1.09.
- **Not exact in the energy itself:** T2 cannot give its target just where it switches off, for any sigma. Its bracket may not go negative, and up to 13 per cent of the pull is left over there (`law.out`).
- **Smallest ball 2 cells:** 0.16 Mpc in the 256^3 gas box, 0.4 Mpc in the halo box. T2 starts at 0.17 Mpc round 1e12 Msun, so small halos miss their innermost added pull.
- The gas is cold and without pressure, as in PKW2. Pressure would smooth the very lumps that carry the gas miss. The forest row is a stand-in, and it still grows with the mesh (-1.6 at 128^3, -3.3 at 256^3).
- Half-mass redshifts of the usual growth history are from memory, PROVISIONAL.
- **Biggest doubt:** the gas miss comes from dense gas in halos, where a pressureless mesh is least to be trusted. If that row fell away the growth row would still fail, by 0.4 to 2.6 on canonical, and that miss rests on few waves.
- Not done: pressure and cooling; T2 letting go at X = 10 (asked for, then withdrawn); a blind review.

## 7. Against the odds written first

GROWTH HOLDS 0.04: it failed. Growth row 0.2 and gas row 0.25: both failed. T2 alone passes gas 0.5: it does not. Halo row 0.25: FRAGILE by the rule; it holds on the mesh, which I had not expected. Halos 0.15 to 0.4 dex heavier: true for a lone one, 0.1 for a counted one.

Files: `mesh.py`, `pm.c`, `words.py`, `words.out` (every mesh number), `halo.py`, `sphere.py`, `sphere.c`, `count.py`, `count.out`, `halos_mesh.py`, `halos_mesh.out`, `halo_table.json`, `exact.py`, `law.py`, `ripples.py`, `BRC5.lean`, `DEPARTURES.md`.
