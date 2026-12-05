# AFS1 result: NO HIT IN THIS GRAMMAR. Nothing any engine found does better than scrambled data at the same complexity

> **A hit is a description of data, not a theory. A null applies only to this grammar, these leaves and this run
> length.** A closed-form formula cannot be graded on G0, G1, G4, G5, G8, G9 or G14. They need an action, a field
> equation or a Boltzmann run, so they read NOT COMPUTABLE FROM A FORMULA whatever the formula is. The owner's name for
> the theory needs every gate to pass with a certificate, and no regression can deliver that by itself.
>
> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. The registered Gaia DR4 wide-binary
> label is UNDECIDED on both footings; this lane did not touch the wide-binary pairs. Adopts nothing.

The owner asked: "at this point we just need to go back to the [AI Feynman] technique of brute forcing equations and
variables and symbolic regression techniques to find the final theory.. please launch a new lane on this with opus
5.5 to crank it computationally". He added: "using the 15 or 16 gates as benchmarks for the flow".

**Files.** Criteria are in `FROZEN_CRITERIA.md`, written before any run, with departures D1-D6 in `DEPARTURES.md`. The
inventory is `INVENTORY.md`. The controls are in `CONTROLS_READ.md`, the real read in `REAL_READ.md` (run once) and
the held-out read in `HELDOUT_READ.md` (run once).

## The answer

| engine | canonical | alt |
|---|---|---|
| (b) exhaustive enumeration, zero float (1.13e9 expressions per run) | NO HIT IN THIS GRAMMAR. Best real / null = 0.982 at complexity 9 (A1 needs <= 0.9) | NO HIT IN THIS GRAMMAR. Best 0.977 at complexity 10 |
| (b) enumeration, one analytic float | NO HIT IN THIS GRAMMAR. Best 0.974 at complexity 7 | NO HIT IN THIS GRAMMAR. Best 0.980 at complexity 10 |
| (c) PySR, W3 (law x 10^E), 3 seeds x 600 iterations | NO HIT IN THIS GRAMMAR. One filter-passing family, ratio 1.011 | NO HIT IN THIS GRAMMAR. Ratio 1.008 |
| (c) PySR, W0 (g_N x 10^F), 3 seeds x 600 iterations | NO HIT IN THIS GRAMMAR. No front entry passes the Solar-System and outer-globular filters | the same |
| (a) structure tests | NO VERDICT (D5). Its planted control failed | NO VERDICT |

No entry passed A1, so none reached validation, the held-out set, RQ3 or the gate card. No word stronger than NO HIT IN
THIS GRAMMAR is earned on either footing. The held-out read graded the incumbent only.

## What the earlier searches covered, and what was new here

The full table is in `INVENTORY.md`.

**What the earlier searches did.**
- BF1 and SY1 searched y, ell, f, s and D, on SPARC and X-COP, against the bare law. BF1 reached 7.5e11 expressions with
  zero floats. SY1 ran PySR with up to two floats.
- AF1 used AF1's seven samples, also against the bare law.
- Neither BF1, SY1 nor AF1 had form B with rules 5 and 6 as the incumbent.

**What was new in this lane.**
- **The incumbent.** Form B with rules 5 and 6, as the record's graders implement them:
  - KRR1's KiDS layout;
  - CDT1's R0 for the HUDs;
  - RB1's hot branch for X-COP;
  - the law for SPARC, LITTLE THINGS, the dSphs and the ellipticals.
- **Five baryon-built leaves never offered to a law search.** None of them is built from an observed speed.
  - r/r_M, the radius in units of the law's own radius;
  - the law's speed against v*(0), the hot / slow quantity;
  - the Newtonian potential depth G M(<r)/(r c^2);
  - the mean enclosed density against rho_DE;
  - the external Newtonian field.
- **Five search classes no law search had used.** The KiDS lensing RAR, the HUDs and AGC 114905, the X-ray
  ellipticals, the dSphs with host fields, and LITTLE THINGS. They sat beside SPARC and X-COP in one class-weighted loss.
- **The gate card as the benchmark.**

## Controls (read and committed before the real read)

- **Planted.** Every engine recovered its planted form.
  - The enumeration found P1 = sw(lm) sp(lx) exactly, noise-free and at the data's own errors.
  - PySR found P1 exactly.
  - PySR found P2 = 0.6 sw(2.5 lm) sp(lx) exactly noise-free, and to rms 0.009 dex at real errors (line 0.02).
- **The scrambled null** is the best scrambled search loss at complexity <= k. The target was permuted within each
  class.

  | | canonical | alt |
  |---|---|---|
  | bare law on the scrambled target | 0.197 | 0.193 |
  | enumeration, zero float, N(9) | 0.163 | 0.165 |
  | enumeration, one float, N(10) | 0.158 | 0.160 |
  | PySR W3, N(25) (no filters, D4) | 0.084 | 0.084 |
  | PySR W0, N(25) (no filters, D4) | 0.199 | 0.197 |

- **Mutate** (null margin 1e-6) returned nothing on every scrambled front and on every real front.
- **Structure control.** On scrambled data R^2_val was -0.75 / -0.78, which passes. The planted relevance test
  failed (D5), because the six leaves are linearly redundant: lx = lphi - ly - 2 lm + a constant.
- **Gate-card controls: 34 of 34 pass** (`gatecard_known.json`). The incumbent, put through this lane's gate machinery,
  reproduced its recorded word on every computable gate, on both footings:
  - G2 FAILS (gamma_v - 1 = 8.16e-6);
  - G3 PASSES (Mars 0.173 of its bound);
  - G6 and G7 PASS;
  - G10 FAILS. Its sub-rows reproduced: G10a 0.054087 / 0.053718; G10c with the HUD median at -0.647 / -0.686 and
    AGC 114905 at -0.727 / -0.765; G10d +0.210 / +0.189;
  - G11 FAILS;
  - G12 PASSES, with chi2 7.716 / 7.014 and LFL1 LEVEL.

  The twin E = 0.5 sw(4 (ly - 6)), built to boost gravity at planetary accelerations, was caught by G3.

## Pareto fronts and where the incumbent sits

The full fronts are in `REAL_READ.md`: complexity against search and validation loss, for each engine, wrapper and
footing. All losses below are class-equal mean squared log10 residuals.

| | search, canonical | validation, canonical | held-out, canonical | search, alt | validation, alt | held-out, alt |
|---|---|---|---|---|---|---|
| incumbent (form B with rules 5, 6) | 0.273 | 0.317 | 0.218 | 0.274 | 0.317 | 0.218 |
| the bare law (E = 0) | 0.197 | 0.234 | 0.174 | 0.193 | 0.229 | 0.168 |
| best front entry | 0.153 to 0.160 | 0.204 to 0.217 | not read | 0.157 to 0.161 | 0.204 to 0.217 | not read |
| scrambled null at the same complexity | 0.151 to 0.163 | | | 0.156 to 0.165 | | |

**The incumbent lies above every front.** On these seven classes it also lies above the bare law, on every split and
both footings.

Its held-out loss comes mostly from three classes:
- KiDS, 0.577 / 0.578. KRR1's truncated layout sits up to 1.4 dex below the law at the KiDS radii, which is G11a's
  FAILS.
- The HUDs, 0.43 / 0.47 (G10c).
- The dSphs, 0.33 / 0.30.

SPARC (0.032) and the ellipticals (0.01-0.014) contribute little.

This is a description of the incumbent on these data. It moves no gate word.

**The front entries beat both the incumbent and the bare law, but not scrambled data.** A within-class permutation
reaches the same loss at the same complexity. The real fronts' gain is therefore between classes: an offset tied to
system mass, which "clusters and lenses differ from discs" already describes. SY1 found the same in an ell switch
("clusters are big"). This lane's grammar finds it in lm, the system's baryonic mass as the law's speed against v*.

## The ten best real entries (canonical, by description length)

None of them passes A1, so none is a candidate. Definitions: sw(v) = 1/(1 + 10^-v), sp(v) = log10(1 + 10^v),
sq(v) = v^2. Each E multiplies the law: g = g_law(g_N) 10^E. The leaves are:
- ly = log10(g_N/a0);
- lx = log10(r/r_M), with r_M = sqrt(G M_sys/a0);
- lm = log10((G M_sys a0)^(1/4)/v*(0));
- lphi = log10(g_N r/c^2);
- lrho = log10(rhobar_b/rho_DE);
- le = log10(max(g_e/a0, 1e-3)).

| # | E (plain algebra) | engine | complexity | floats | search | validation | null N(k) |
|---|---|---|---|---|---|---|---|
| 1 | sp(lm) x sw(lphi/le) | enum, zero float | 7 | 0 | 0.1637 | 0.2127 | 0.1632 |
| 2 | sp(lm + 1/2) x sw(ly lx) | enum, zero float | 9 | 0 | 0.1595 | 0.2105 | 0.1625 |
| 3 | (1/2) sw(lm lrho) | enum, zero float | 6 | 0 | 0.1680 | 0.2044 | 0.1685 |
| 4 | sw(lm)^2 x sp(lphi/le) | enum, zero float | 8 | 0 | 0.1631 | 0.2174 | 0.1631 |
| 5 | 4 sp(ly lx) sp(lm) | enum, zero float | 10 | 0 | 0.1586 | 0.2095 | 0.1613 |
| 6 | sw(-2.3252 lm^2) | PySR W3 | 5 | 1 | 0.1529 | 0.2137 | 0.1512 |
| 7 | 2.816 sp(lm) sw(ly lx) | enum, one float | 7 | 1 | 0.1567 | 0.2116 | 0.1608 |
| 8 | 0.5064 sw(lm lrho) | enum, one float | 4 | 1 | 0.1680 | 0.2044 | 0.1685 |
| 9 | -10.58 sw(ly lx) sw(lm) / lphi | enum, one float | 9 | 1 | 0.1555 | 0.2134 | 0.1585 |
| 10 | sp(lm lrho) | enum, zero float | 4 | 0 | 0.1911 | 0.2317 | 0.1911 |

Every row is driven by lm: a boost that switches on as the system's baryonic speed approaches v*. Row 6 is close to 1
for lm near 0 (clusters, lm 0.05-0.19) and falls towards 0 for galaxies. Where the formulas also read le, lphi or
ly lx, those leaves separate the dSphs, KiDS and SPARC.

**Both footings.** The same zero-float formulas recur on the alt front at the same complexity, for example rows 2, 3
and 4 (alt search 0.1616, 0.1718, 0.1643). PySR's row 6 recurs on alt with its float at -2.158. None of them passes A1
on either footing, so A6 does not arise.

## The gate card

No candidate reached the gate card. The incumbent's card, on the held-out subsets, is the same on both footings:
- 7 computable gates read 4 PASSES (G3, G6, G7, G12) and 3 FAILS (G2, G10, G11).
- G0, G1, G4, G5, G8, G9 and G14 read NOT COMPUTABLE FROM A FORMULA.
- G13 and G11b read NOT COMPUTED HERE, and G11c too (D3).
- G15 reads NOT DECIDED, the same for every formula.

These are the recorded words, reproduced. RQ3 was not run, because no candidate reached A4. Its CRG1 inputs on disk
today hold only MANIFEST.txt, and would have to be rebuilt in a copy first.

**A structural fact the card makes plain.** G3 (S2) and G6 test the same filters the search applied. A free formula
(W0) must itself be Newtonian at planetary accelerations and at the outer globulars' r_h. No PySR W0 entry, real or
scrambled, managed that in 600 iterations. Form B passes those gates through its screen L*, which is part of the
action; a formula cannot supply it. For W3 entries this lane granted the action's screen, so only the layout term had
to vanish there.

## What the structure tests saw (information only; engine (a) reads NO VERDICT, D5)

- The interpolant does not transfer to the validation systems: R^2_val is -0.61 / -0.62, against 0.97 on the toy.
- No frozen split reads separable (S from 0.44 to 1.05, line 0.10).
- No leaf pair shows translational symmetry.
- Its leading gradient direction is about 0.77 lx - 0.62 lm, carrying 85 % of the variance, so the surface is not
  one-dimensional.

Read with the null, the within-class surface the interpolant learns on the search systems does not carry over to new
systems.

## What a longer run or a wider grammar would and would not change

- **Would not change.** A longer run, more seeds or a larger L2 cap lowers the real and scrambled fronts together. The
  real fronts already track the scrambled ones to within 2-3 % at every complexity, and their best real/null ratio
  (0.974) is far from the 0.9 margin.
- **Would change: a different null.** The frozen within-class point permutation keeps each class's level. It therefore
  cannot credit a law whose content is a class-level layout, which is what rules 5 and 6 are. A null that permutes
  whole systems' profiles within a class, or keeps profiles intact and shuffles system-level leaves, would test
  between-system structure. That needs new criteria.
- **Would change: more data per class.** Classes with few systems (X-COP 7 clusters, KiDS 4 bins, ellipticals 7)
  dominate a class-equal loss with very few independent systems. The KiDS ESD stacks with their covariance (KRR1, HFG1)
  or the per-lens KiDS arrays would add systems.
- **Would change: leaves this lane left out.** The gas share f (SR3: it acts as a sample label), redshift (a class
  flag here) and a galaxy's measured size or surface density at fixed r/r_M (CDT1's named gap). The leaf set should
  also be made non-redundant before any structure test is run.
- **What no regression changes.** G0, G1, G4, G5, G8, G9 and G14 need an action. G6 and G3 are passed by form B's
  screen, which a formula can only assume. A layout law found from data would still have to be delivered by an action
  term outside form B's family before G0 could move (JCL1).

## Departures

All committed before use. They are listed in `DEPARTURES.md`.
- D1: no hard filters on the planted runs.
- D2: the real-front mutate check ran inside the real read.
- D3: G11c NOT COMPUTED HERE; G12's Milky Way baryon field from LFL1's construction, with candidate bands recomputed
  and validated; KiDS incumbent at z = 0.
- D4: PySR's null taken without filters.
- D5: engine (a) reads NO VERDICT.
- D6: D4 applies to PySR only.

D4 and D5 went in one commit.

## Compute

- **Wall time.** About 2 h 08 min, 16:12:53 to 18:21:18 EST, against a budget of 10 h. Worker wall-seconds totalled
  45,016, about 12.5 CPU-hours.
- **Workers and memory.** Six single-threaded workers under `caffeinate -i nice -n 17`. The first PySR worker measured
  1.22 GB resident, and the peak over the run was 1.37 GB (cap 2 GB).
- **Watchdog.** No pause. Free memory stayed at 56-94 %, swap fell from 9.0 to 4.6 GB, and free disk read
  159.9-164.2 GB.
- **Workload.** 938 tasks:
  - 32 PySR searches of 600 iterations;
  - 900 enumeration chunks, about 1.13e9 expressions per run x 6 runs;
  - 6 structure-test fits.
- **Disk and network.** work/ took 637 MB and runs/ 20 MB, both git-ignored. No network was used, and PySR stayed
  offline.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
