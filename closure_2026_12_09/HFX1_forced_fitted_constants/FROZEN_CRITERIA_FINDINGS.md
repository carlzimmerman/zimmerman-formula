# HFX1 — forced-constant read of every fitted number in the best model: CRITERIA (findings form)

**Carl's decision (relayed in chat): "Findings only."** The full frozen criteria and the search engine (alphabet
construction, depth and pruning rules, enumeration code) stay local and are not in the repository. This file gives
the parts needed to read the findings: targets, windows, landing tolerance, null sizes, gates, words, controls and
the by-hand guess.

**Pre-registration.** The full criteria file was frozen before any window scan, search or null was run:
sha256 `7e94863e08f8a428fccef8e1df849ba0bfafd02adf41119af23c90b2c2bab681`, recorded at **2026-12-10T00:11:40Z**
in a local freeze note (sha256 of that note `ccd3ae6ece3c5fe0ab7a35b2827be1069af02feb9200e5e5cdc4dd519e6d197b`).
The criteria file still has that hash. Two departures (D1 watchdog, D2 kappa window) are in `DEPARTURES.md`, each
written before it was used.

**Not blind, disclosed.** Before the freeze, one timing run graded MUT1's D1 member (11 / 4 / 2 / 0 on both
footings, as stored), and MUT1's checkpoint was read.

Information only: adopts nothing, changes no gate word. Footings never pooled. No network.
kappa = 1/2 and 5.41 FITTED.

## Targets

Graded with MUT1's own grader (`mut1_core.evaluate`, commit b36f99d5a4, sha256 of `mut1_core.py` c0c26b4d…4c1,
asserted at run time), canonical and alt footings.

| member | constants read |
|---|---|
| M_ERF (MUT1 D1): switch g* = 1e-10; hi erf[r / 11.74 kAU], w = 1.23; lo step[r / 49.99 pc] | g*, L_hi, w, L_lo |
| M_GK (MUT1 main, canonical run 1 best): hi gk[r / 12.66 kAU] x cedge[r / (2.27 kAU (M/Msun)^(1/6)), m = 7.33]; lo step[r / 88.94 pc] | g*, L_gk, L_ce, m, L_lo |
| FORM B: step at L* = 25 pc | L* |
| kappa (the "2" of 5.79 = 2 sqrt(8 pi/3) in a0 = cH0/5.79) | kappa |

The charge share 5.41 is not re-read here (ATT1); the band-pass screen's tidal scales are not re-read (TSK1).

## Windows and landing tolerance

The **window** of a constant is the contiguous log10 interval around its value, all other constants held, over
which MUT1's 17-word row is unchanged. Scanned in 0.05-dex steps out to +-2 dex (or MUT1's parameter range for
w and m), then each edge bisected to 0.005 dex; an edge at the scan limit is reported open. **A value lands if its
log10 lies inside the window.** kappa: D2.

## Alphabet (described, not listed)

Two tiers, never pooled. **CORE** has gravity and cosmology constants only: G, c, H0, the critical and dark-energy
densities, Lambda, and the footing's a0. **BODY** is CORE plus the gate inputs that set a screen's scale: the Sun's
mass, Pal 4's mass and the Galaxy's field at the Sun. The field is left out for g*, since that would be circular. On
top of these, pure numbers built from small integers, pi and Z = sqrt(32 pi/3). There are no fitted numbers and no
galaxy, cluster or particle quantities.

## Nulls (Gate A)

Per constant, per tier, per footing. **N1**: 600 random target windows of the same width, centres log-uniform over
the constant's prior range (lengths 0.1 kAU to MUT1's LMAX; g* 1e-12 to 1e-9; w, m over MUT1's parameter ranges;
kappa 0.1 to 10). **N2**: 200 random alphabets of equal size. **N3**: 200 shuffled alphabets. Surplus bits = -log2(p_max x multiplicity),
where p_max is the largest of the three p values at the simplest landing. Floored at 1/200, capped at
log2(prior range / width). Multiplicity = 2 tiers x the constants read on the footing.

**Pre-registered consequence.** No window of card width (expected 0.05 to 1 dex) can reach the 10-bit line, so
FORCED was expected to be unreachable.

## Gates and words

- **A**: at least 10 surplus bits.
- **B**: pure numbers carry provenance (Z, pi, 3), with at most one free small integer.
- **C**: the landing is one of the theory's own scales (a0; r_M = sqrt(GM/a0) or r_e = sqrt(GM/g_e) for a gate
  body; a provenance pure number), and the same reduced form also lands a second, independent window.

Words, per constant and footing:
- **FORCED**: A, B and C all pass.
- **NUMEROLOGY-LEVEL**: at least one landing, but some gate fails.
- **NO LANDING**: nothing lands.

## Shape search (zero fitted constants in the screen)

The carrier and cold sector are form B's; kappa and 5.41 stay fitted. The switch is at g* = the footing's a0.

**hi branch: 540 options**, 15 forced shapes times 36 forced scales.
- Shapes: step; gk; erf with w = 1/2, 1, 2; pow and cedge with m = 1, 2, 3, 4; logramp with w = 1, 2.
- Scales:
  - k·r_M with gamma = 1/2, i.e. each body's own MOND radius;
  - k·r_M(Sun) as a fixed length;
  - k·r_e(Sun) as a fixed length;
  - a field key at k·a0;
  - each with k in {1, 2, 1/2, 3, 1/3, pi, 1/pi, Z, 1/Z}.

**lo branch: 27 forced steps.**
- k·r_M with gamma = 1/2;
- k·sqrt(G M_Pal4 / a0) as a fixed length;
- a field key at k·a0.

**Funnel.** hi options are graded with lo fixed at form B's 25 pc step. lo options are graded with hi fixed at
M_ERF's erf. Then the forced-hi × forced-lo combinations that keep their rows are graded in full; if none do, the
best 20 × best 10. Words come from full grades only.

**Words**, per footing:
- **ZERO-FIT MEMBER BEATS FORM B**: P ≥ 11, F ≤ 5, NG = 0 (MUT1's line).
- **TIES**: a member reads exactly 10 / 5 / 2 / 0.
- **NONE**: otherwise.

## Controls

- **K0**: the a0 leaf is removed. The search must re-find cH0/Z (alt) and cH0 Omega_L^(1/2)/Z (canonical) inside
  a0 x [0.95, 1.05], and Z inside 5.79 x [0.95, 1.05].
- **K1**: the planted pi·sqrt(G M_sun/a0), with M_ERF's L_hi width, must land.
- **MUTATE**: with G's dimension made wrong, K0's G-forms and the K1 plant must be lost, and a window placed in a
  gap of the library must read NO LANDING.
- **Grader control**: form B reads 10 / 5 / 2 / 0.

## By-hand guess (before any number)

- g* lands a0: NUMEROLOGY-LEVEL, natural scale.
- L_hi, w, m, L_lo, L*, kappa: NUMEROLOGY-LEVEL.
- Shape search: TIES or BEATS on at least one footing, 40 %. The guess expected only a fixed length near 22 to
  270 pc built from Pal 4's mass to work in the lo branch.
