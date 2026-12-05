# AFS2 FROZEN CRITERIA: AFS1's best layout-law fronts read once on the held-out systems

> **POST HOC IN DESIGN.** This acceptance was designed AFTER AFS1's real read was seen. Committed ALONE, before any
> held-out target is opened for any candidate. Changes go in an append-only `DEPARTURES.md`, each entry committed before
> it is used, saying which numbers had been seen.
>
> A formula that holds out is a description of these data. It is not a theory and not a replacement of rules 5 and 6;
> the adopted rules change only by the owner's dated decision. G0, G1, G4, G5, G8, G9 and G14 are NOT COMPUTABLE FROM A
> FORMULA, and the owner's name for the theory needs every gate to pass with a certificate. kappa = 1/2 and 5.41
> FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. The registered Gaia DR4 wide-binary label is UNDECIDED on
> both footings. Adopts nothing.

Lane folder: `closure_2026_12_05/AFS2_layout_law_held_out_read/`. AFS1's folder
(`closure_2026_12_05/AFS1_symbolic_search_across_gates/`) is read-only: its code is imported with bytecode writing off,
its data files and committed fronts are read, and no search is re-run.

## 1. What has and has not been seen (disclosure)

**Seen:**
- every AFS1 front entry's SEARCH and VALIDATION loss (`REAL_READ.md`, `real_read.json`);
- the scrambled nulls;
- the held-out class-equal loss of the incumbent (0.2178 / 0.2178) and of the bare law (0.1737 / 0.1681);
- the incumbent's per-class held-out losses: SPARC 0.032, XCOP 0.073 / 0.069, LT 0.072 / 0.064, DSPH 0.33 / 0.30,
  KIDS 0.577 / 0.578, HUD 0.43 / 0.47, ELL 0.014 / 0.010;
- the incumbent's gate card.

**Not seen:** any candidate's loss, residual or word on any held-out system.

## 2. The candidates (fixed by a rule on SEARCH and VALIDATION only; `afs2_candidates.py`, output `candidates.json`)

**Rule (the coordinator's).** For each AFS1 engine group and footing, the pool is the union of AFS1's committed 'front'
and 'front_val'. One-float enumeration entries that appear only in 'front_val' get c by the engine's own rule. From the
pool, take:
- the entry with the lowest validation loss at complexity <= 9, <= 15 and <= 25;
- the simplest entry within 5 % of the best validation loss.

A form enters only if the same form appears on both footings' pools, with numbers abstracted and constants refitted per
footing. Algebraic duplicates are merged and at most 12 kept.

**Considered and excluded (on one footing's pool only):**
- canonical enum_z: `sw(lm lrho)/(sw(lrho) - ly)` and `sw(lm lrho)/(1 - (ly - lm))`;
- alt enum_z: `sw(lm lrho)/(sw(1) - ly)` and `sw(lm lrho) (lrho - le)/le^2`;
- canonical enum_c: `c sp(lx + lrho) sw(lm lrho)`; alt enum_c: `c (lx + lrho) sw(lm lrho)`;
- the canonical PySR string `sw(lm^2 / -0.4301)`, which is algebraically C3's canonical entry: the string form differed,
  so it was listed as one-footing, and C3 carries it.

**Candidates (E multiplies the law: g = g_law(g_N) x 10^E).** Notation: sw(v) = 1/(1 + 10^-v). The leaves are:
- lm = log10((G M_sys a0)^(1/4) / v*(0)), with v*(0) = 668.5 / 807.9 km/s;
- lrho = log10(rhobar_b / rho_DE), with rhobar_b = 3 g_N/(4 pi G r) and rho_DE = 4 a0^2/(c^2 G).

| id | E | canonical | alt | floats | AFS1 search / validation loss (canonical; alt) |
|---|---|---|---|---|---|
| C1 | c x sw(lm x lrho) | c = 0.506426 | c = 0.462506 | 1 | 0.1680 / 0.2044; 0.1716 / 0.2059 |
| C2 | (1/2) x sw(lm x lrho) | - | - | 0 | 0.1680 / 0.2044; 0.1718 / 0.2062 |
| C3 | sw(k x lm^2) | k = -2.325215715206998 | k = -2.158454952515385 | 1 | 0.1529 / 0.2137; 0.1571 / 0.2128 |

**What they do physically.** Leaf ranges are AFS1's search and validation rows, canonical. lm >= 0 means the law's
speed for the system's baryons is at or above v*, the hot side that rule 5 governs. lrho < 0 means the mean enclosed
baryon density has fallen below rho_DE: far outskirts.

**C1 and C2** give a boost of up to about 10^0.5 that switches on when lm x lrho > 0. That happens when the system is
fast (lm > 0, the dense parts of clusters), or slow but probed where its mean density is below rho_DE (lm < 0 and
lrho < 0, the lensing outskirts).
- Dwarf spheroidal: lm -2.6 to -1.1, lrho 1.8 to 6.6; the product is -17 to -2, so E <= 0.005 (the law).
- Spiral: lm -1.4 to -0.4, lrho 2.7 to 8.8; E is about 0 except the outer points of the most massive, up to about 0.04.
- Elliptical: lm about -0.5, lrho 4 to 6.3; E <= 0.01.
- Cluster (X-COP): lm 0.11 to 0.19, lrho 2.3 to 3.7; E about 0.32 to 0.42 dex.
- Lensing stack (KiDS): lm about -0.6, lrho -2.0 to 3.4; E rises outward from about 0 to 0.48 dex where the mean density
  falls below rho_DE.

So C1 and C2 have the shape of rules 5 and 6 (a hot branch, and a change of layout at large radius), written as one
switch in baryonic quantities. Whether that shape holds on unseen systems is what this lane tests.

**C3** gives a boost that peaks at about 0.5 dex when lm is near 0, that is when the law speed is near v*. It fades as
lm moves away from 0.
- Dwarfs: about 0.
- Spirals: about 0 for lm near -1; up to about 0.3 dex for the most massive (lm about -0.4).
- Ellipticals: about 0.12 to 0.28 dex.
- Clusters: about 0.45 to 0.49 dex.
- Lensing stacks: about 0.07 to 0.14 dex at every radius.

## 3. The held-out test (per footing, canonical and alt never pooled)

**Data.** AFS1's held-out rows (`work/heldout/heldout_<foot>.npz` in AFS1's folder). Their sha256 is checked against
AFS1's `data_manifest.json` before use.

**Power floor, stated before reading.** A class needs at least 3 held-out SYSTEMS, or it reads NO POWER. Held-out
systems per class (`data_manifest.json`): SPARC 39, X-COP 1, LITTLE THINGS 5, dSph 23, KiDS 1 (a mass bin), HUD 27
(incl. AGC 114905 if held out), ellipticals 1. So **X-COP, KiDS and the ellipticals read NO POWER**: one held-out
system each.
- The decisive test runs on the powered classes: SPARC, LT, DSPH, HUD.
- The all-seven-class numbers are printed beside it as information, labelled "includes NO POWER classes".

**Comparators.** Each candidate is compared with:
- the incumbent (form B with rules 5 and 6, as fixed in section 4);
- the bare law (E = 0).

**Statistics.** Loss is the class-equal mean of the class mean squared log10 residual, over the powered classes.
Per-class losses are printed for every class so that no class carries the result unseen.

1. **Paired bootstrap over held-out SYSTEMS:** 4000 draws, seed 20261207, systems resampled with replacement within each
   powered class. The statistic is D = L(candidate) - L(comparator). BOOT-PASS iff the 97.5th percentile of D < 0.
2. **System-level permutation null:** 2000 permutations, seed 20261208.
   - What is permuted: the system-level inputs (M_sys and the external field g_e) across held-out systems, carried to
     every point of a system. The leaves lm, lx and le are recomputed; ly, lphi and lrho stay as they are.
   - The gain is G = L(comparator) - L(candidate).
   - PERM-PASS iff G_real > the 97.5th percentile of G_perm.
   - Two versions: permuted within each powered class (W), and across all powered classes (X). The pass needs both.
3. **Prediction separation.** If the candidate's E differs from the comparator's log10 g by less than 0.02 dex rms on
   every powered class's held-out points, the test against that comparator reads NO POWER.

**Words, per candidate.**
- **HOLDS OUT, BEATS THE INCUMBENT AND THE BARE LAW:** BOOT-PASS and PERM-PASS against both comparators, on both
  footings, with the gate card attached.
- **HOLDS OUT, BEATS THE INCUMBENT ONLY:** the same against the incumbent only, on both footings.
- **NO POWER:** prediction separation below 0.02 dex rms against both comparators on both footings.
- **DOES NOT HOLD OUT:** otherwise.

**Lane word:**
- A LAYOUT LAW HOLDS OUT (which, with its card), if any candidate holds out;
- otherwise NO POWER, if every candidate reads NO POWER;
- otherwise NONE HOLDS OUT.

## 4. The incumbent checked as hard as the candidates (before the held-out read of any candidate)

For each class, AFS1's incumbent evaluation is compared with the record's own graded form-B (or law) residual, on the
record's own statistic. All AFS1 points are used: the incumbent's held-out residuals are already seen.

| class | record's statistic | AFS1's incumbent | reproduced iff |
|---|---|---|---|
| SPARC | QX8 algebraic law, pooled rms 0.054087 / 0.053718 (per-galaxy Upsilon). Form B's recorded G10a 0.0563 / 0.0558 adds the exact-field correction | the law at fixed Upsilon 0.5 / 0.7 | the algebraic statistic within 2e-4 (AFS1 known answer) |
| LT | RQ3 A9, the law's median E -0.02515 / -0.06403 (26 galaxies, oh2015) | the law, point mass, SL1's 20 galaxies | median residual within 0.03 dex |
| DSPH | EFR1's R0 ("form B as deposited") = X1's Delta[iso AQUAL L*0] per system | algebraic law at g_N = G (M*/2)/r12^2 | median absolute per-system difference <= 0.03 dex |
| KIDS | PD1 P2 (the record's G11a for form B): sh = log10(g_B / g_law(g_bar)), mean -0.133 / -0.150, worst -0.635 / -0.675 | KRR1 M3_formB at z = 0 (AFS1 D3) | mean sh within 0.03 dex |
| HUD | CDT1 R0, HUD median -0.647 / -0.686, AGC 114905 -0.727 / -0.765 | CDT1 R0 | within 0.01 (AFS1 known answer) |
| XCOP | RB1 KA-1, PD1 bracket share 5.41: mean log(M_obs/M_B) +0.0185 / +0.0096 (RB1's points) | RB1 pd1_system / pd1_g_sys on BF1's points | mean residual within 0.03 dex (different radii: stated) |
| ELL | QX18 +0.210 / +0.189 | the law | within 0.005 (AFS1 known answer) |

**If a class is not reproduced:**
- the record's own per-point evaluation replaces AFS1's incumbent where it can be computed per point: KiDS by PD1's
  kids() with its z = 0 share table, executed read-only; dSph by X1's Delta[iso AQUAL L*0];
- otherwise the class is excluded from the incumbent comparison.

The change to the incumbent's held-out loss is reported either way. The held-out test against the incumbent uses the
reproduced (or replaced) incumbent.

## 5. Gates and RQ3 (only for a candidate that holds out)

AFS1's gate card, imported unedited (`gatecard.py`), beside the incumbent's card. Computable gates: G2, G3, G6, G7,
G10, G11, G12. Action-level gates read NOT COMPUTABLE FROM A FORMULA. G13 reads NOT COMPUTED HERE, and G15 NOT DECIDED.

RQ3_acceptance_v2: attempted only for a candidate that holds out. Its CRG1 inputs would be rebuilt INTO A COPY inside
this folder by the record's `extract_inputs.py`, with the original unedited. If that cannot be done, the result says so.

## 6. Known answers before the held-out read of any candidate

- **(a)** The incumbent's and the bare law's held-out losses over all seven classes reproduce AFS1's committed values to
  1e-4: 0.2178 / 0.2178 and 0.1737 / 0.1681.
- **(b) Planted class-level law, on synthetic held-out targets** (log10 g_law + E_P + each point's error x a standard
  normal draw, seed 20261209; no real held-out target used). E_P = 0.2 sw(2 (lm + 1)), which varies from system to
  system in the powered classes. The plant as candidate against the bare law must read BOOT-PASS and PERM-PASS (W and
  X) on both footings.
- **(c) Noise twin.** The same formula with lm replaced by a per-system draw (normal, lm's held-out mean and sd, seed
  20261210), on the same synthetic targets, must NOT read PERM-PASS and BOOT-PASS together.

## 7. Compute and order

One or two processes, under 2 GB each, `nice -n 17`. No search; no network. Commit order:
1. this file ALONE;
2. code, the incumbent check and the known answers;
3. the held-out read (once);
4. gate cards if needed;
5. RESULT.md.

Explicit paths only; nothing pushed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
