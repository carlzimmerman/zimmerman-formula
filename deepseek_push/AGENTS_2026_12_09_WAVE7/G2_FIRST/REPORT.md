# G2_FIRST result: the q band-pass does not separate the 20 kAU pair from Pal 4, and the brief's own parameters miss both criteria

**Lane 4 of WAVE7. Information only: changes no gate word; adopts nothing. kappa = 1/2 and 5.41
FITTED. Footings never pooled. No network. Every input pinned by SHA-256 in `numbers.json`.**

**First line.** The band-pass does not survive its own kill test.
- The best-fitting parameters that give the 20 kAU pair its DR4 8-16 % (q1 0.05-0.06, q2 0.40-0.60, n 2) put
  **Pal 4's low-q corner at S = 0.42-0.62** and its median at 0.07-0.14. G6's pass is the S = 0
  cell; the p = 0.05 allowance is S <= 0.155 / 0.133.
- The parameters that keep Pal 4 below that allowance read a **pooled gamma of 1.095 / 1.121**,
  below Arm A's band (1.1614-1.1814 / 1.1917-1.2267). The screen misses G2.
- **Cassini is clean by 50+ orders of magnitude** (q = 3.1e7, S = 2e-55). Cassini is not the
  squeeze; the squeeze is undivided, G2 against G6.
- The brief's own (q1, q2, n) = (0.16, 4, 8) **misses both**: its pooled gamma is 1.019 / 1.043
  (below the band) and it gives Pal 4 S = 0.9998. Its binary reads S = 0.0248-0.1224, never 0.14.

The rest of this report is the arithmetic behind those four sentences.

---

## 1. The binary's q: the brief's number is right

`g_self = G (1.5 Msun)/(20 kAU)^2 = 2.2244e-11 m/s^2` (the brief's 2.22e-11 to 0.2 %). Then

| g_ext (m/s^2) | source | q = g_self/g_ext |
|---|---|---|
| 1.7784e-10 | `GEXT_PHYS` = 1.9 a0_can (wide_binary_pipeline) | 0.12508 |
| 1.78e-10 | the brief's bracket, low end | 0.12496 |
| 1.9e-10 | `GPRI`, the field the pipeline puts in every pair (XR22 prereg_primary) | 0.11707 |
| 2.2e-10 | the brief's bracket, high end | 0.10111 |

**q = 0.101-0.125**, the brief's band reproduced. Note q is a strong function of the convention
used for `r`: at the 20-30 kAU projected-separation bin the population's own median is
`q = 0.0564` (a projected 25 kAU pair has r3d ~ 28 kAU). With n = 8 that convention factor
enters S to the 8th power. Both values are used where they belong below.

The 20 kAU pair is not special in q: at fixed 20 kAU the DR4 mass range 0.6-2.5 Msun spans
q = 0.047-0.195, i.e. S = 5.4e-5 to 0.830 under the brief's (0.16, 4, 8). "The binary sits at
the low edge" is a statement about one chosen mass, not about 20 kAU.

## 2. What S the DR4 boost needs: 0.48-0.96, not 0.14

The record's committed bare-law per-bin template (`tss1_bins.json`, S = 1, chi2 48.83 / 84.54)
at 15-20 and 20-30 kAU is 0.16764 / 0.16730 (canonical) and 0.20092 / 0.20159 (alt). A target
velocity excess of 8-16 % therefore needs

| target | S (canonical) | S (alt) |
|---|---|---|
| 0.08 | 0.4772 | 0.3982 |
| 0.10 | 0.5965 | 0.4977 |
| 0.14 | 0.8351 | 0.6968 |
| 0.16 | 0.9544 | 0.7963 |

The brief's `S ~ 0.14` gives `0.14 x 0.1673 = 0.0234` (canonical) / `0.0282` (alt): 2.3-2.8 %,
**below the smallest DR4 bin** (0.0291 +- 0.0155) and 3-7x short of the target. In the per-pair
normalisation (median `gamma_PQ - 1 = 0.369` for a 1.5 Msun pair at 18-22 kAU) 8-16 % needs
S = 0.217-0.434, and 0.14 gives 5.2 %. Under either reading the brief's 0.14 is not 14 %.

**Where the 8-16 % comes from: it does not follow from the field equations.** Form B's EFE gives
`gamma_v - 1 = 8.1e-6` at 20 kAU (FRZ1's G2 row, CQ2/C6), Newtonian on both footings. The
0.14-0.16 exists only in the screen template. The template is an interpolation in q with three
free constants (q1, q2, n -- and n is a fifth constant beyond the four the brief allows:
5.41, the modulus mass, q1, q2). So this is compatibility, not derivation, and the report says
so plainly.

And even as a template it would not be out of the woods. RGT1's re-grade of form B-T found that
the carrier's own S' (key-variation) term -- the piece a static template leaves out -- drives
G1's quadrupole to 1.43-1.60 x Park and G2's pooled gamma down to the estimator's 0.90 floor,
on both footings. No carrier is built for this band-pass either, so a template that cleared
G2 and G6 would still have to survive that term.

## 3. The brief's own (0.16, 4, 8) cannot deliver the brief's own table

`S(q)` with q1 = 0.16, q2 = 4, n = 8:

| q | S | where |
|---|---|---|
| 0.1011 | 0.0248 | binary, high field |
| 0.1171 | 0.0759 | binary, GPRI |
| 0.1251 | 0.1224 | binary, GEXT_PHYS (its maximum on the band) |
| 0.0564 | 2.4e-4 | the 20-30 kAU bin's actual median q |
| 0.15 | 0.3737 | the 105's stated top edge |
| 0.4604 | 0.9998 | Pal 4's low corner |
| 1.4867 | 0.9996 | Pal 4's geometric middle |
| 4.8012 | 0.1884 | Pal 4's top corner |
| 3.12e7 | 2e-55 | Cassini |

Three consequences, each arithmetic:

1. **14 % needs q = 0.1275, above the binary's top edge 0.1251.** The brief's parameters cannot
   reach 14 % anywhere in its own stated band.
2. **The 105's top edge reads 0.3737, three times the binary's 0.1224.** The brief's rows 1 and
   2 (105 -> ~0, WB -> 0.14) are not what its own screen produces. The stated bands also
   overlap on [0.10, 0.125], where the same q must read both 0 and 0.14 -- impossible for any
   function of q. *This is flagged for lane 3 (G10c), not graded here.*
3. **Per-bin, the boost lands in the wrong place.** The seven-bin prediction at the brief's
   parameters is

   `[0.0275, 0.0869, 0.1402, 0.1493, 0.1112, 0.0360, 0.0021]` against DR4's
   `[0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035]`,

   chi2 **31.38** (canonical, full population; Newton is 27.67) and 54.12 (alt). The boost is
   at 5-10 kAU and gone by 20-30 kAU; the data have their largest bin at 20-30 kAU. The
   reason is visible in the per-pair law: `gamma_PQ - 1` **rises** with separation (0.082,
   0.183, 0.322, 0.364, 0.368, 0.369, 0.369 across the seven bins), so a lower edge that kills
   low q kills the pairs that carry most of the pooled signal.

## 4. Pal 4: the record's q is 0.46-4.80, not 5-15

Recomputed from D10's row (`L_V 1.838e4`, `R_GC 104.05 kpc`, core radius 13.13-15.88 pc), the
CFG332 MF-slope M/L bracket, and the D10 MW-field model (`Mb` 4e10, 6e10, `Mb_hi`):

- `g_self = 6.1326e-12` to `3.3593e-11 m/s^2`;
- `E = 6.997e-12, 8.639e-12, 1.260e-11` (canonical) / `7.667e-12, 9.459e-12, 1.332e-11` (alt);
- **q = 0.4867-4.8012 (canonical) / 0.4604-4.3817 (alt)**, equal to ALT1's committed band to
  8.9e-16.

The WAVE7 brief's Pal 4 row says 41-49 pc and q ~ 5-15. D10's core radius is 13.13-15.88 pc,
and q ~ 5-15 would need a radius near 5-7 pc or an external field 3-10x smaller. Neither is in
the record, so the record's value is used.

**G6's allowance.** P4R1's two committed cells for Pal 4's central cell: S = 0 (form B's
L* = 25 pc screen) gives Delta chi2 = +1.776 / +1.819; S = 1 (unscreened law) gives
+15.092 / +17.080, NEWTON PREFERRED. Interpolating linearly in S, the one-parameter p = 0.05
line (3.8415) is crossed at **S = 0.1551 / 0.1325**. This is an indicative allowance, labelled
as such; the robust statement is that G6's pass is the S ~ 0 cell and S = 1 is rejected at
Delta +15.

At the brief's (0.16, 4, 8) every Pal 4 corner is above the allowance: 0.9998 (low), 0.9996
(middle), 0.1884 (top). More generally, **for every q1 <= 4/25** -- which includes every screen
that boosts the binary, since that needs q1 < 1/8 < 4/25 -- the low corner reads S > 0.999
(`S_pal4low_gt` in the Lean certificate). The kill does not depend on where q1 sits.

## 5. Cassini: not the squeeze

`g_self(1 AU) = 5.9316e-3`, so q = 2.70e7-3.33e7. With the brief's n = 8, S = 2e-55. S reaches
the Newtonian threshold 0.02 only if q2 >= 1.9e7 (n = 8), or >= 1.3e4 even at n = 0.5. The
brief's q2 = 4 is 3.5-6.9 decades below. Mars and Saturn likewise: q = 1.2e7-1.4e7 and
2.9e5-3.6e5, S = 2e-53 to 2e-52 and 2e-40 to 1.2e-39.

**G1 is clean and provides no counterweight.** The band-pass's upper edge is doing no work at
all in the Solar System; the only system it must exclude below the SPARC/dwarf interior is
Pal 4.

## 6. The grid: no (q1, q2, n) both fits DR4 and keeps Pal 4

1,056 points (11 q1 x 12 q2 x 4 n, both footings), the record's own 716,117-pair population,
per-pair `gamma = 1 + S(q_i)(gamma_PQ,i - 1)` (the S-patching TSS1 verified to 1e-15). Controls:
S = 1 reproduces the committed bare chi2 48.83 / 84.54 and template exactly; S = 0 reproduces
27.67; the fast template equals ARA6's `sepbins` to 2e-16. The grid runs on a 1-in-3 subsample
(bare chi2 48.19 against 48.83); every point quoted is re-run on the full population.

| family | what it meets | best chi2 (canonical / alt) | S(Pal 4 low) | 20-30 kAU excess |
|---|---|---|---|---|
| best chi2 overall | DR4 bins | **4.86 / 5.77** (0.20, 0.80, 2 / 0.20, 0.60, 2) | 0.632 / 0.529 | 0.016 / 0.019 |
| best that delivers 8-16 % and p >= 0.05 | both DR4 statistics | **9.04 / 10.35** (0.05, 0.60, 2 / 0.06, 0.40, 2) | 0.622 / 0.423 | 0.088 / 0.090 |
| best that keeps S(Pal4) <= allowance | G6 | 14.05 / 14.15 (0.08, 0.20, 2 / 0.16, 0.40, 16) | 0.154 / 0.095 | 0.051 / 0.001 |
| the brief (0.16, 4, 8) | neither | 31.38 / 54.12 | 0.9998 | 0.0021 / 0.0026 |

- On the grid's subsample, points with `chi2 <= 14.07` (p >= 0.05) number 134 canonical / 82
  alt, and **none of them has S(Pal 4) <= the G6 allowance** (0/134, 0/82); the closest is
  0.1561 against 0.1551.
- **But the bins-level exclusion is marginal, and one point survives it.** Re-run on the full
  population, (q1, q2, n) = (0.08, 0.20, 2) lands at chi2 **14.05** and S(Pal 4 low) **0.1541**
  -- at the p = 0.05 line and 0.6 % under the allowance. Its 20-30 kAU excess is **5.1 %**,
  below the 8 % floor, and its pooled gamma is **1.095 / 1.121**, below the band. So it is a
  survivor at the bins line that misses G2's own target.
- Points with `S(Pal4) <= allowance` **and** a >= 8 % excess at 20-30 kAU exist (28 / 30), but
  their best chi2 is **15.09 / 17.42** -- below p = 0.05.
- All 24 / 17 points that deliver 8-16 % and fit at p >= 0.05 have S(Pal 4 low) >= 0.156.
- The grid's best G2 points all have **n = 2**, not the brief's n = 8: a steep edge cannot hold
  S ~ 0.5 across the 15-30 kAU range where the data need it.

## 7. The pooled gamma (G2's own gate quantity)

Four 30,000-pair realisations, common random numbers, CW1's registered estimator. This run's N
control is 0.9969 / 0.9925, so every reading is calibrated by the offset to CW1's committed N
(1.0019 / 1.0100). The PQ control then returns 1.1631 / 1.2000 against CW1's 1.1494 / 1.2081
(|diff| 0.014 / 0.008 -- the realisation scatter, comparable to the band width).

| screen | canonical | alt | Arm A band |
|---|---|---|---|
| N (S = 0) | 1.0019 | 1.0100 | below |
| PQ (S = 1, bare law) | 1.1631 | 1.2000 | **in band** |
| constant S = 0.14 | 1.0263 | 1.0412 | below |
| brief (0.16, 4, 8) | **1.0188** | **1.0431** | below |
| Pal 4-safe (0.08, 0.20, 2) | **1.0950** | **1.1212** | below |
| best chi2 (0.20, 0.80, 2) | 1.0706 | 1.0925 | below |
| G2-fitting (0.05, 0.60, 2) | **1.1769** | **1.2225** | **in band** |

**Every screen that reads in band boosts Pal 4: the bare law (S = 1) and the G2-fitting
(0.05, 0.60, 2) with S(Pal 4 low) = 0.62 / 0.42. Every screen that keeps Pal 4 below the
allowance reads below the band.** The brief's own parameters read 1.019 / 1.043: the screen
misses G2's pooled criterion outright, by 0.14 in gamma, while Pal 4 reads 0.9998.

The reason is section 3's per-pair profile: the boost rises with separation, and the band-pass's
lower edge removes exactly the separations that carry it.

## 8. The kill, stated

> **If the band-pass is tuned to give the 20 kAU pair the DR4 8-16 %, Pal 4's core gets
> S = 0.42-0.62 (low corner) and 0.07-0.14 (median). If it is tuned to keep Pal 4 below G6's
> allowance, G2's pooled gamma falls to 1.095 / 1.121, below Arm A's band. The brief's own
> parameters do neither: they give the binary 2-12 %, Pal 4 0.9998, and a pooled gamma of
> 1.019 / 1.043.**

Cassini does not rescue this: it is 50+ orders of magnitude away from feeling the screen, so
there is no third system to absorb the tension. The squeeze is G2 against G6 alone.

## 9. What would change the answer

1. **An action whose EFE already gives 8-16 % at 20 kAU** (today it gives 8.1e-6). Then no
   screen is needed at all, and Pal 4 is untouched. This is the only route that does not fight
   the q-ordering.
2. **An upper edge between q = 0.117 and q = 0.46** (q2 <= 0.37 for the allowance, <= 0.28 for
   S <= 0.02). This does keep Pal 4 out, but it puts every SPARC/dwarf inner curve (q = 1-15)
   above the window, so the full boost they need is gone (G10a), and it still needs n >= 14 to
   separate the 105's 0.15 from the binary's 0.117.
3. **A screening variable that is not monotone in q.** ALT1 already found no one-variable
   screen in size, density, T, g_int, g_tot or g_int/g_ext; q is the last of that family, and
   this lane closes it.
4. **Pal 4's q really at 5-15** -- which needs a core radius near 5-7 pc or an E 3-10x smaller.
   The record has neither; P4R1's load-bearing M/L cannot move the radius.

## 10. Controls, limitations, files

Controls (all pass): pins (6 SHA-256 against TSS1's committed list, plus tss1_bins.json's own
hash for the record); K_BARE, K_NEWT, K_Q,
K_TMPL (2e-16), K_SUB; the Pal 4 q-band reproduction against ALT1 (8.9e-16); the PQ and N
estimator controls above; Lean exit 0 with axioms exactly {propext, Classical.choice,
Quot.sound} on all 23 theorems, and the mutant exits 1.

Limitations, stated:
- The lane is not blind.
- Pal 4's q band is an input from D10/P4R1/ALT1, not derived here.
- G6's allowance is a linear interpolation between two committed cells, not a graded number.
- The pooled estimator's realisation scatter (0.008-0.024) is comparable to the band width;
  the differences that carry the kill (0.08-0.15 in gamma) are 4-10x that.
- The grid's n is limited to {2, 4, 8, 16}; n = 1 and n >= 32 were not run.
- Static weak field only; no action produces this band-pass (the same gap TWR1/TSS1 recorded).

Files: `g2_algebra.py` (closed-form), `g2_bins.py` (7 bins + grid), `g2_pool.py` (pooled
gamma), `G2_FIRST.lean` / `G2_FIRST_MUTATE.lean` (certificate + mutant), `numbers.json` (every
number with its provenance), `run_*.log`, `*_lean.out`. Re-run with `./run_all.sh`.
Lean needs the repo's Mathlib project: `cd fable_independent_2026/lean_2026 && lake env lean
<abs path>/G2_FIRST.lean`.

**Changes no gate word. Adopts nothing.**
